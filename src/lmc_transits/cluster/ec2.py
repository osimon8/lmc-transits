"""Launch, list and terminate EC2 worker instances.

Instances join the tailnet with a Tailscale auth key, install the worker from the
coordinator, and run until the queue is empty. Cost guards:
- ``--exit-when-idle``: the worker exits after N idle minutes and the instance powers off;
  instances are launched with shutdown behaviour = terminate, so powering off deletes them.
- ``--max-hours``: a hard ``shutdown`` timer set at boot, whatever happens.
- Spot instances by default (much cheaper; an interrupted worker's tasks just get requeued).

Needs AWS credentials (``aws configure`` or env vars) and a Tailscale auth key in
~/.config/lmc-transits/tailscale-authkey (reusable + ephemeral + pre-approved recommended).
Launch in us-east-1: the TESS archive also lives there on AWS Open Data, and MAST is close.
"""

from __future__ import annotations

import textwrap

from .client import CONFIG_DIR, load_token

TAG = {"Key": "Project", "Value": "lmc-transits"}
AMI_CPU = "/aws/service/canonical/ubuntu/server/24.04/stable/current/amd64/hvm/ebs-gp3/ami-id"
AMI_GPU = "/aws/service/deeplearning/ami/x86_64/base-oss-nvidia-driver-gpu-ubuntu-22.04/latest/ami-id"
SG_NAME = "lmc-transits-worker"


def user_data(coordinator, token, ts_key, max_hours, idle_minutes, slots=None):
    slot_arg = f" --slots {slots}" if slots else ""
    return textwrap.dedent(f"""\
        #!/bin/bash
        set -euxo pipefail
        # Hard cost cap: power off (= terminate) after {max_hours} h no matter what.
        shutdown -h +{int(max_hours * 60)}
        export HOME=/root
        curl -fsSL https://tailscale.com/install.sh | sh
        tailscale up --authkey='{ts_key}' --hostname="lmc-ec2-$(cat /var/lib/cloud/data/instance-id)"
        mkdir -p /root/.config/lmc-transits && umask 077 && echo '{token}' > /root/.config/lmc-transits/token
        for i in $(seq 1 30); do curl -fsS {coordinator}/dist/info && break; sleep 10; done
        curl -fsSL {coordinator}/bootstrap/worker.sh -o /root/worker.sh
        LMC_CACHE_DIR=/mnt/lmc-cache bash /root/worker.sh --exit-when-idle {idle_minutes}{slot_arg} || true
        tailscale logout || true
        shutdown -h now
        """)


def _clients(region):
    import boto3
    s = boto3.Session(region_name=region)
    return s.client("ec2"), s.client("ssm")


def _security_group(ec2):
    """A group with no inbound rules: workers only make outbound connections."""
    vpcs = ec2.describe_vpcs(Filters=[{"Name": "isDefault", "Values": ["true"]}])["Vpcs"]
    if not vpcs:
        raise SystemExit("no default VPC in this region; create one or pass a subnet")
    vpc = vpcs[0]["VpcId"]
    found = ec2.describe_security_groups(Filters=[{"Name": "group-name", "Values": [SG_NAME]},
                                                  {"Name": "vpc-id", "Values": [vpc]}])["SecurityGroups"]
    if found:
        return found[0]["GroupId"]
    g = ec2.create_security_group(GroupName=SG_NAME, Description="lmc-transits workers (egress only)", VpcId=vpc,
                                  TagSpecifications=[{"ResourceType": "security-group", "Tags": [TAG]}])
    return g["GroupId"]


def launch(count, instance_type, coordinator, region="us-east-1", spot=True, gpu=False, max_hours=6.0,
           idle_minutes=20, slots=None, disk_gb=60, dry_run=False):
    token = load_token()
    key_file = CONFIG_DIR / "tailscale-authkey"
    if not token:
        raise SystemExit("no coordinator token in ~/.config/lmc-transits/token")
    if not key_file.exists() and not dry_run:
        raise SystemExit(f"put a Tailscale auth key in {key_file} (Tailscale admin → Settings → Keys)")
    ts_key = key_file.read_text().strip() if key_file.exists() else "<tailscale-authkey>"
    ud = user_data(coordinator, token, ts_key, max_hours, idle_minutes, slots)
    req = dict(InstanceType=instance_type, MinCount=count, MaxCount=count, UserData=ud,
               InstanceInitiatedShutdownBehavior="terminate",
               BlockDeviceMappings=[{"DeviceName": "/dev/sda1", "Ebs": {"VolumeSize": disk_gb, "VolumeType": "gp3",
                                                                        "DeleteOnTermination": True}}],
               TagSpecifications=[{"ResourceType": "instance", "Tags": [TAG, {"Key": "Name", "Value": "lmc-worker"}]}],
               MetadataOptions={"HttpTokens": "required"})
    if spot:
        req["InstanceMarketOptions"] = {"MarketType": "spot", "SpotOptions": {
            "SpotInstanceType": "one-time", "InstanceInterruptionBehavior": "terminate"}}
    if dry_run:
        shown = {k: v for k, v in req.items() if k != "UserData"}
        print("Would request (region", region, "):", shown)
        print("--- user data (secrets redacted) ---")
        print(ud.replace(token, "<token>").replace(ts_key, "<tailscale-authkey>"))
        return []
    ec2, ssm = _clients(region)
    req["ImageId"] = ssm.get_parameter(Name=AMI_GPU if gpu else AMI_CPU)["Parameter"]["Value"]
    req["SecurityGroupIds"] = [_security_group(ec2)]
    r = ec2.run_instances(**req)
    ids = [i["InstanceId"] for i in r["Instances"]]
    print(f"launched {len(ids)} x {instance_type} ({'spot' if spot else 'on-demand'}) in {region}: {', '.join(ids)}")
    print(f"they appear in the dashboard once booted (~3-5 min); hard stop after {max_hours} h")
    return ids


def list_instances(region="us-east-1"):
    ec2, _ = _clients(region)
    r = ec2.describe_instances(Filters=[{"Name": f"tag:{TAG['Key']}", "Values": [TAG["Value"]]},
                                        {"Name": "instance-state-name", "Values": ["pending", "running", "stopping"]}])
    rows = [i for res in r["Reservations"] for i in res["Instances"]]
    for i in rows:
        print(f"{i['InstanceId']}  {i['InstanceType']:<14} {i['State']['Name']:<9} launched {i['LaunchTime']:%Y-%m-%d %H:%M}"
              f"  {i.get('InstanceLifecycle', 'on-demand')}")
    if not rows:
        print("no lmc-transits instances running")
    return rows


def terminate(ids=None, region="us-east-1"):
    ec2, _ = _clients(region)
    if not ids:
        ids = [i["InstanceId"] for i in list_instances(region)]
    if ids:
        ec2.terminate_instances(InstanceIds=ids)
        print(f"terminating {', '.join(ids)}")
    return ids
