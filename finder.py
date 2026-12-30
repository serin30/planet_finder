"""How small a planet can my code find?  Data: star K2-3 (NASA K2 mission)."""
import json
import numpy as np

STAR_RADIUS, STAR_MASS = 0.561, 0.601   # in Suns (Crossfield et al. 2015)
SUN_IN_EARTHS = 109.1                   # Sun radius / Earth radius


def load(path):
    """Read time (days) and brightness (1.0 = normal)."""
    try:
        data = np.loadtxt(path, delimiter=",")
    except OSError:
        raise SystemExit("Data file not found: " + path)
    return data[:, 0], data[:, 1]


def search(time, flux, periods):
    """Fold the data at each period and look for the deepest dip."""
    noise = np.std(flux)
    best = {"score": 0}
    for period in periods:
        bins = int(period / 0.04)                      # about 1 hour each
        place = ((time % period) / period * bins).astype(int) % bins
        total = np.bincount(place, flux - 1, bins)
        count = np.bincount(place, minlength=bins)
        ts = np.concatenate(([0], np.cumsum(np.r_[total, total[:7]])))
        cs = np.concatenate(([0], np.cumsum(np.r_[count, count[:7]])))
        for width in (2, 3, 5, 7):                     # dip length in bins
            s = ts[width:width + bins] - ts[:bins]     # running sum
            n = cs[width:width + bins] - cs[:bins]
            score = -s / np.sqrt(np.maximum(n, 1)) / noise
            score[n < 4] = 0
            i = int(np.argmax(score))
            if score[i] > best["score"]:
                best = {"score": float(score[i]), "period": float(period),
                        "depth": float(-s[i] / n[i]),
                        "middle": (i + width / 2) / bins * period,
                        "length": width / bins * period}
    return best


def in_dip(time, p, margin=1.5):
    """True for the points that fall inside a planet's dips."""
    p_ = p["period"]
    distance = (time - p["middle"] + p_ / 2) % p_ - p_ / 2
    return np.abs(distance) < p["length"] / 2 * margin


def planet_radius(depth):
    return float(np.sqrt(max(depth, 0)) * STAR_RADIUS * SUN_IN_EARTHS)


def orbit_au(period):
    """Kepler's third law: a^3 = M * P^2 (AU, years, Suns)."""
    return float((STAR_MASS * (period / 365.25) ** 2) ** (1 / 3))


def add_fake(time, flux, radius, period, start):
    """Put a simple box-shaped fake planet into the data."""
    depth = (radius / (STAR_RADIUS * SUN_IN_EARTHS)) ** 2
    star_au = STAR_RADIUS * 0.00465
    length = period / np.pi * star_au / orbit_au(period)
    fake = {"period": period, "middle": start, "length": length}
    new = flux.copy()
    new[in_dip(time, fake, 1.0)] -= depth
    return new


def main():
    time, flux = load("k2_3.csv")
    periods = np.exp(np.arange(np.log(2), np.log(46), 0.0004))
    keep = np.ones(len(time), bool)
    planets = []
    for name, nasa in [("b", 10.0547), ("c", 24.6467), ("d", 44.557)]:
        p = search(time[keep], flux[keep], periods)
        p.update(radius=planet_radius(p["depth"]), au=orbit_au(p["period"]))
        planets.append(p)
        print(f"Planet {len(planets)}: period {p['period']:.3f} d, radius "
              f"{p['radius']:.2f} Earths, score {p['score']:.1f}")
        keep &= ~in_dip(time, p)                       # hide it, search again

    # Experiment: hide fake planets in the data without the found dips
    t, f = time[keep], flux[keep]
    radii, fake_periods = [0.3, 0.4, 0.5, 0.6, 0.7], [3, 7, 12, 18, 25]
    rng = np.random.default_rng(1)                     # same result every run
    grid = []
    for radius in radii:
        row = []
        for period in fake_periods:
            found = 0
            for _ in range(5):
                true_p = period * rng.uniform(0.95, 1.05)
                new = add_fake(t, f, radius, true_p, rng.uniform(0, true_p))
                got = search(t, new, periods)
                found += abs(got["period"] - true_p) / true_p < 0.01
            row.append(int(found))
        grid.append(row)
        print("radius", radius, row, flush=True)

    step = 4
    result = {"planets": planets, "radii": radii, "periods": fake_periods,
              "grid": grid, "time": np.round(time[::1] - time[0], 3).tolist(),
              "ppm": np.round((flux - 1) * 1e6).astype(int).tolist()}
    with open("results.json", "w") as file:
        json.dump(result, file)


if __name__ == "__main__":
    main()
