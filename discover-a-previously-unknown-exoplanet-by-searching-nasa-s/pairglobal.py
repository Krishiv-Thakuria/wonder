"""Stress-test the local eclipse solutions with a second optimizer and larger eccentricities."""

from scipy.optimize import differential_evolution, minimize

from pair6257 import data, np, optimizer, write
from pairpredict import catalog


def fitglobal(col, name, parity):
    t, y, section, n, w, proj, m = data(col)
    use = (
        np.ones(len(w), bool)
        if name == "all"
        else np.isin(section, list(catalog()[name]))
    )
    # Primary and secondary are timed from a single ephemeris, no independent offsets.
    objective = optimizer((t, y, section, n, w * use, proj, m), 4.0, 1.0, 1.0, parity)
    bounds = [(-1.8, 1.8), (-1.8, 1.8), (0.42, 1.0), (0, 0.98), (-0.92, 0.92)]
    sol = differential_evolution(
        objective,
        bounds,
        seed=4000 + col * 2 + parity,
        popsize=12,
        maxiter=120,
        tol=0.00005,
        polish=False,
    )
    clean = minimize(
        objective,
        sol.x,
        bounds=bounds,
        method="Nelder-Mead",
        options=dict(maxiter=1200, xatol=1e-5, fatol=1e-6),
    )
    x = clean.x
    notes, _, loss = objective(x, True)
    assert max(notes["h1"], notes["h2"]) < 17.25
    model = proj(loss)
    gain = -w * model * (2 * y + model)
    assert abs(gain[use].sum() + clean.fun) < 0.0001
    out = dict(
        col=col,
        train=name,
        parity=parity,
        t0=x[0],
        drift=x[1],
        q=x[2],
        b=x[3],
        ecc_signed=x[4],
        **notes,
        train_gain=sum(gain[use]),
        test_gain=sum(gain[~use]) if name != "all" else "",
        before_polish=-sol.fun,
        neval=sol.nfev + clean.nfev,
    )
    print(
        col,
        name,
        parity,
        np.round([x[4], notes["h1"], notes["h2"], sum(gain[use]), sum(gain[~use])], 3),
        flush=True,
    )
    return out


if __name__ == "__main__":
    rows = []
    for name in ["all", "spoc", "qlp"]:
        for col in (0, 1):
            for parity in (0, 1):
                rows.append(fitglobal(col, name, parity))
            write("pairglobal.csv", rows)
