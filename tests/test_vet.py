"""Deep-vetting tests (halo/vet.py) on synthetic data where the right answer is known."""

import numpy as np
import pytest

from lmc_transits.halo import vet


def _lc(rng, depth=2e-3, period=3.1, t0=1500.4, dur=0.12, frac=0.1, sigma=8e-4, gaps=()):
    t = np.arange(1500.0, 1526.0, 10 / 1440)
    for a, b in gaps:
        t = t[(t < a) | (t > b)]
    x = (t - t0 + 0.5 * period) % period - 0.5 * period
    y = vet.trapezoid(x, depth, dur, frac) + rng.normal(0, sigma, len(t))
    edges = np.r_[t[0], t[-1], *[v for g in gaps for v in g]]
    return {"t": t, "y": y, "e": np.full(len(t), sigma), "sector": np.full(len(t), 5), "edges": np.sort(edges)}


def test_events_consistent_transits_pass():
    rng = np.random.default_rng(0)
    lc = _lc(rng)
    ev = vet.event_table(lc, 3.1, 1500.4, 0.12)
    assert len(ev) == 9          # 1500.4 + 3.1 n for n = 0..8
    v, mean = vet.test_events(ev, 2e-3, 0.12)
    assert v["verdict"] == "pass", v
    assert mean == pytest.approx(2e-3, rel=0.2)


def test_events_signal_from_one_glitch_fails():
    rng = np.random.default_rng(1)
    lc = _lc(rng, depth=0.0)
    # one deep "event" at a gap edge carries everything
    tc = 1500.4 + 3 * 3.1
    lc["y"][np.abs(lc["t"] - tc) < 0.05] -= 0.02
    lc["edges"] = np.sort(np.r_[lc["edges"], tc + 0.06])
    ev = vet.event_table(lc, 3.1, 1500.4, 0.12)
    v, _ = vet.test_events(ev, 2e-3, 0.12)
    assert v["verdict"] == "fail", v


def test_shape_v_versus_u():
    rng = np.random.default_rng(2)
    u = vet.test_shape(_lc(rng, depth=4e-3, frac=0.08, sigma=4e-4), 3.1, 1500.4, 0.12)
    v = vet.test_shape(_lc(rng, depth=4e-3, frac=0.5, sigma=4e-4), 3.1, 1500.4, 0.12)
    assert u["ingress_frac"] < 0.25 and u["verdict"] == "pass"
    assert v["ingress_frac"] >= 0.4 and v["verdict"] == "warn"


def _cube(rng, src_xy, amp, n=1300, size=11, period=3.1, t0=1500.4, dur=0.12, stars=((5.0, 5.0, 1e4),)):
    t = np.linspace(1500.0, 1526.0, n)
    frames = np.zeros((n, size, size))
    x = (t - t0 + 0.5 * period) % period - 0.5 * period
    intr = np.abs(x) < dur / 2
    for sx, sy, f in stars:
        img = vet._psf(size, size, sx, sy, 0.9) * f
        frames += img
    src = vet._psf(size, size, *src_xy, 0.9) * amp
    frames[intr] -= src
    frames += rng.normal(0, 2.0, frames.shape)
    return t, frames, np.zeros(n, int)


def test_difference_image_finds_the_eclipsing_neighbour():
    rng = np.random.default_rng(3)
    stars = ((5.0, 5.0, 2e4), (7.6, 5.4, 4e3))          # target, neighbour 2.6 px away
    t, cube, q = _cube(rng, (7.6, 5.4), 400.0, stars=stars)
    diff, err, direct, n = vet.difference_image(t, cube, q, 3.1, 1500.4, 0.12)
    xs, ys = np.array([5.0, 7.6]), np.array([5.0, 5.4])
    fits, free = vet.locate_source(diff, err, xs, ys, 0.9)
    assert fits[1][0] < fits[0][0] - 9, "neighbour should fit the difference image much better"
    assert free[0] == pytest.approx(7.6, abs=0.3) and free[1] == pytest.approx(5.4, abs=0.3)


def test_difference_image_on_target():
    rng = np.random.default_rng(4)
    stars = ((5.0, 5.0, 2e4), (7.6, 5.4, 4e3))
    t, cube, q = _cube(rng, (5.0, 5.0), 60.0, stars=stars)
    diff, err, direct, n = vet.difference_image(t, cube, q, 3.1, 1500.4, 0.12)
    fits, free = vet.locate_source(diff, err, np.array([5.0, 7.6]), np.array([5.0, 5.4]), 0.9)
    assert fits[0][0] < fits[1][0]
    assert np.hypot(free[0] - 5.0, free[1] - 5.0) < 0.5
    dx, dy, s = vet.fit_direct(direct, np.array([5.2, 7.8]), np.array([4.9, 5.3]), np.array([2e4, 4e3]))
    assert dx == pytest.approx(-0.2, abs=0.1) and s == pytest.approx(0.9, abs=0.15)


def test_neighbour_capability():
    nb = [{"source_id": 1, "sep": 30.0, "g": 12.0}, {"source_id": 2, "sep": 40.0, "g": 19.0}]
    v = vet.neighbour_test(nb, 11.0, 0.01, None, vet.VetTaskConfig())
    # a 1% dip: the G=12 star (40% of the flux) could do it with ~3.5% eclipses, the G=19 one can't
    assert v["n_can_mimic"] == 1 and v["can_mimic"][0]["source_id"] == "1"
    # ...but it is 30" away, so the pixel test can tell: the verdict waits for it
    assert v["verdict"] == "resolved"
    assert vet.settle_neighbours(v, {"verdict": "pass"})["verdict"] == "pass"
    assert vet.settle_neighbours(v, {"verdict": "n/a"})["verdict"] == "warn"
    v = vet.neighbour_test(nb[1:], 11.0, 0.01, None, vet.VetTaskConfig())
    assert v["verdict"] == "pass"
    # a bright star 5" away can't be separated by TESS at all
    v = vet.neighbour_test([{"source_id": 3, "sep": 5.0, "g": 13.0}], 11.0, 0.01, None, vet.VetTaskConfig())
    assert v["verdict"] == "warn" and v["n_unresolved"] == 1
    assert vet.settle_neighbours(v, {"verdict": "pass"})["verdict"] == "warn"


def test_pixels_must_show_the_light_curve_signal():
    events = [{"sector": 1, "err": 1e-3}, {"sector": 1, "err": 1e-3}, {"sector": 2, "err": 1e-3}, {"sector": 2, "err": 1e-3}]
    pv = {"test": "pixels", "verdict": "n/a", "reason": "faint", "diff_snr": 1.5, "sectors": [1, 2]}
    assert vet.pixels_vs_lightcurve(pv, events, 30.0)["verdict"] == "warn"
    assert vet.pixels_vs_lightcurve(dict(pv, diff_snr=20.0, verdict="pass"), events, 30.0)["verdict"] == "pass"
    # a weak light-curve signal can't be expected to show in the pixels
    assert vet.pixels_vs_lightcurve(pv, events, 9.0)["verdict"] == "n/a"


def test_gaia_rv():
    assert vet.gaia_rv_test({"ruwe": 1.0, "rv_chisq_pvalue": 1e-6, "rv_renormalised_gof": 12, "rv_nb_transits": 20},
                            3.0, 0.8)["verdict"] == "fail"
    assert vet.gaia_rv_test({"ruwe": 2.1}, 3.0, 0.8)["verdict"] == "warn"
    ok = vet.gaia_rv_test({"ruwe": 1.0, "rv_chisq_pvalue": 0.4, "rv_renormalised_gof": 0.5, "rv_nb_transits": 16,
                           "radial_velocity_error": 1.0}, 3.0, 0.8)
    assert ok["verdict"] == "pass" and 5 < ok["companion_mass_limit_mjup"] < 100


def test_far_centroid_fails_even_without_a_better_gaia_star():
    pv = {"test": "pixels", "verdict": "warn", "reason": "x", "centroid_offset_arcsec": 163.0, "centroid_offset_err_arcsec": 5.0}
    assert vet.pixel_offset_rule(pv)["verdict"] == "fail"
    assert vet.pixel_offset_rule(dict(pv, centroid_offset_arcsec=15.0))["verdict"] == "warn"     # under a pixel
    assert vet.pixel_offset_rule(dict(pv, centroid_offset_err_arcsec=40.0))["verdict"] == "warn"  # not significant


def test_pixels_pointing_at_a_close_neighbour_warn():
    pv = {"test": "pixels", "verdict": "pass", "reason": "x", "centroid_offset_arcsec": 4.7, "centroid_offset_err_arcsec": 1.2,
          "best_is_target": False, "dchi2_target_minus_best": 156.0, "best_source": "9", "best_sep_arcsec": 4.6, "best_g": 15.1}
    assert vet.pixel_offset_rule(pv)["verdict"] == "warn"
    assert vet.pixel_offset_rule(dict(pv, dchi2_target_minus_best=5.0))["verdict"] == "pass"


def test_transit_model_and_density_fit():
    assert vet.occulted_flux([0.0], 0.1, 0, 0)[0] == pytest.approx(0.99, abs=1e-4)
    rng = np.random.default_rng(0)
    t = np.arange(0, 27, 10 / 1440)
    P, t0 = 3.0, 1.0
    y = vet.transit_model(t, t0, P, 0.1, 10.0, 0.3, 0.4, 0.25) - 1 + rng.normal(0, 5e-4, len(t))
    fit = vet.fit_transit({"t": t, "y": y, "e": np.full(len(t), 5e-4)}, P, t0, 0.1)
    rho_true = 3 * np.pi * 10.0**3 / (6.674e-8 * (P * 86400) ** 2)
    assert fit["p"] == pytest.approx(0.1, rel=0.05)
    assert fit["rho_fit"] == pytest.approx(rho_true, rel=0.3)
    # a Sun-like star with that density passes; a star 30x less dense (a giant) fails
    assert vet.test_physics(fit, 1.0, rho_true / 1.41, 0.01, 1.0, P)["verdict"] == "pass"
    assert vet.test_physics(fit, 3.0, 0.9 * 27 * rho_true / 1.41 / 30, 0.01, 1.0, P)["verdict"] == "fail"


def test_timing_catches_wandering_transits():
    rng = np.random.default_rng(0)
    t = np.arange(0, 27, 10 / 1440)
    P, t0 = 3.0, 1.0
    clean = vet.transit_model(t, t0, P, 0.1, 10.0, 0.3) - 1 + rng.normal(0, 5e-4, len(t))
    assert vet.test_timing({"t": t, "y": clean, "e": np.full(len(t), 5e-4)}, P, t0, 0.1)["verdict"] == "pass"
    y = np.zeros_like(t)
    for n in range(9):
        tc = t0 + n * P + rng.uniform(-0.05, 0.05)
        m = np.abs(t - tc) < P / 2
        y[m] += vet.transit_model(t[m], tc, P, 0.1, 10.0, 0.3) - 1
    y += rng.normal(0, 5e-4, len(t))
    assert vet.test_timing({"t": t, "y": y, "e": np.full(len(t), 5e-4)}, P, t0, 0.1)["verdict"] == "fail"


def test_centroid_defers_to_pixels_and_saturation():
    from lmc_transits.halo.vet import saturation_rule, settle_centroid
    cen = {"test": "centroid", "verdict": "fail", "reason": "centroid moves"}
    assert settle_centroid([cen], {"verdict": "pass", "best_is_target": True})[0]["verdict"] == "warn"
    assert settle_centroid([cen], {"verdict": "fail", "best_is_target": False})[0]["verdict"] == "fail"
    assert settle_centroid([cen], {"verdict": "n/a"})[0]["verdict"] == "fail"
    pf = {"test": "pixels", "verdict": "fail", "reason": "offset"}
    assert saturation_rule(pf, 7.2)["verdict"] == "warn"
    assert saturation_rule(pf, 12.0)["verdict"] == "fail"


def _lcf(t, y, sigma):
    return {"t": t, "y": y, "e": np.full(len(t), sigma), "sector": np.ones(len(t), int), "edges": np.array([t[0], t[-1]]),
            "texp": np.full(len(t), 10 / 1440)}


def test_single_event_domination():
    from lmc_transits.halo.vet import test_single_event
    big = [{"snr": 20.0}] + [{"snr": 1.0}] * 3
    assert test_single_event(big, 21.0)["verdict"] == "fail"
    even = [{"snr": 3.0}] * 10
    assert test_single_event(even, 9.5)["verdict"] == "pass"


def test_asymmetry_catches_ramp():
    from lmc_transits.halo.vet import test_asymmetry
    rng = np.random.default_rng(0)
    t = np.arange(0, 30, 10 / 1440)
    P, t0, dur = 3.0, 1.0, 0.15
    x = (t - t0 + 0.5 * P) % P - 0.5 * P
    box = np.where(np.abs(x) < dur / 2, -5e-3, 0.0)
    ramp = np.where((x > -dur / 2) & (x < dur / 2), -5e-3 * (x + dur / 2) / dur, 0.0)     # deepening ramp
    noise = rng.normal(0, 5e-4, len(t))
    assert test_asymmetry(_lcf(t, box + noise, 5e-4), P, t0, dur, 5e-3)["verdict"] == "pass"
    assert test_asymmetry(_lcf(t, ramp + noise, 5e-4), P, t0, dur, 2.5e-3)["verdict"] == "fail"


def test_model_fit_and_oddeven_timing():
    from lmc_transits.halo.vet import fit_transit, test_model_fit, test_timing, transit_model
    rng = np.random.default_rng(1)
    t = np.arange(0, 40, 10 / 1440)
    P, t0 = 3.3, 1.2
    y = transit_model(t, t0, P, 0.1, 10.0, 0.2) - 1
    good = _lcf(t, y + rng.normal(0, 1e-3, len(t)), 1e-3)
    fit = fit_transit(good, P, t0, 0.13)
    assert test_model_fit(good, P, t0, 0.13, fit, 12)["verdict"] == "pass"
    weak = _lcf(t, 0.03 * y + rng.normal(0, 1e-3, len(t)), 1e-3)
    assert test_model_fit(weak, P, t0, 0.13, fit_transit(weak, P, t0, 0.13), 5)["verdict"] == "fail"
    # Eccentric EB at half its period: even eclipses late (90 min: fail; 40 min: warn).
    for shift, want in ((90, "fail"), (40, "warn")):
        ecc = transit_model(t, t0, 2 * P, 0.15, 10.0, 0.2) + transit_model(t, t0 + P + shift / 1440, 2 * P, 0.15, 10.0, 0.2) - 2
        v = test_timing(_lcf(t, ecc + rng.normal(0, 5e-4, len(t)), 5e-4), P, t0, 0.13)
        assert v["verdict"] == want and "odd and even" in v["reason"], (shift, v)


def _fake_cube(eclipse_on, depth=0.05, n=1500, seed=0):
    from astropy.wcs import WCS
    from lmc_transits.halo.vet import _psf
    w = WCS(naxis=2)
    w.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    w.wcs.crval = [150.0, -30.0]
    w.wcs.crpix = [8.0, 8.0]
    w.wcs.cdelt = [-21 / 3600, 21 / 3600]
    rng = np.random.default_rng(seed)
    t = 2000 + np.arange(n) * (10 / 1440)
    P, t0, dur = 2.5, 2000.6, 0.12
    intr = np.abs((t - t0 + 0.5 * P) % P - 0.5 * P) < dur / 2
    # target at the centre (G=12), neighbour 3 px east (G=12.5)
    pos = [(7.0, 7.0, 1.0), (4.0, 7.0, 10 ** (-0.4 * 0.5))]
    cube = np.zeros((n, 15, 15))
    for k, (x, y, f) in enumerate(pos):
        lc = np.where(intr & (k == eclipse_on), 1 - depth, 1.0)
        cube += 5000 * f * lc[:, None, None] * _psf(15, 15, x, y, 0.8)[None]
    cube += 50 + rng.normal(0, 5, cube.shape)
    stars_nb = [{"source_id": "nb", "ra": 150.0 + 3 * 21 / 3600 / np.cos(np.radians(30.0)), "dec": -30.0, "g": 12.5, "sep": 63.0}]
    return (t, cube, np.zeros(n, int), w), stars_nb, (P, t0, dur)


def test_deblend_names_the_eclipsing_star():
    from lmc_transits.halo.deblend import deblend_test
    for on, want in ((0, "pass"), (1, "fail")):
        (t, cube, q, w), nb, (P, t0, dur) = _fake_cube(on)
        target = {"source_id": "tgt", "g": 12.0}
        lc_depth = 0.05 if on == 0 else 0.05 * 0.63 / 1.63         # the blended light curve's depth
        v, rows = deblend_test(1, 150.0, -30.0, target, nb, [(1, t, cube, q, w)], P, t0, dur, lc_depth)
        assert v["verdict"] == want, (on, v["reason"])
        if want == "fail":
            assert "nb" in v["reason"]
