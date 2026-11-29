"""Sharp monthly bounds for the strong-shock, two-period economy."""
import csv
from itertools import combinations, product
from pathlib import Path

import numpy as np


FOLDER = Path(__file__).resolve().parent
ALPHA = .356
D_REFERENCE = 1 - (1 - .013)**5
M = 5.45 * 1.03**3 / (5.45 - 3)
DELTA = M - 1
W = 1 + ALPHA * DELTA
TOL = 1e-9
HORIZONS = ("5y", "10y", "5y5y")
STATES = np.array(list(product((0, 1), repeat=4)))
H1, H2, D1, D2 = STATES.T
H10 = H1 | H2
EVENTS = np.array([H1, H10, H2])
IID = np.array([(D1 == i) & (D2 == j) for i, j in product((0, 1), repeat=2)])
PRICING = np.array([H1 * M**D1, H10 * M**(D1 + D2), H2 * M**(D1 + D2)])
OVERLAP = np.array([H1 * (D1 - ALPHA), H10 * ((D1 | D2) - ALPHA), H2 * (D2 - ALPHA)])
RHS_IID = [[1., -2., 1.], [0., 1., -1.], [0., 1., -1.], [0., 0., 1.]]
ORDERS = np.array([[1., DELTA, 0.], [1., 2 * DELTA, DELTA**2], [1., 2 * DELTA, DELTA**2]])


def evaluate(coef, point):
    return (coef[..., 2] * point + coef[..., 1]) * point + coef[..., 0]


def roots(coef):
    c, b, a = coef.transpose(2, 0, 1)
    degree_two = np.abs(a) > 1e-12
    degree_one = ~degree_two & (np.abs(b) > 1e-12)
    disc = b**2 - 4 * a * c
    valid = degree_two & (disc >= -1e-13)
    discriminant = np.sqrt(np.maximum(disc, 0.))
    denom = np.where(degree_two, 2 * a, 1.)
    root1 = np.where(valid, (-b - discriminant) / denom, np.nan)
    root2 = np.where(valid, (-b + discriminant) / denom, np.nan)
    root1 = np.where(degree_one, -c / np.where(degree_one, b, 1.), root1)
    return root1, root2


class Bounds:
    def __init__(self, matched):
        self.matrix = np.vstack([IID, PRICING, OVERLAP[list(matched)]])
        self.matched = matched
        n = self.matrix.shape[0]
        candidates = np.array(list(combinations(range(16), n)))
        square = self.matrix[:, candidates].transpose(1, 0, 2)
        nonsingular = np.abs(np.linalg.det(square)) > 1e-9
        self.cells = candidates[nonsingular]
        self.inverse = np.linalg.inv(square[nonsingular])
        self.events = EVENTS[:, self.cells].transpose(1, 0, 2)
        print("Moments", matched, "bases", len(self.cells), flush=True)

    def monthly(self, q, get_bounds):
        rhs = np.vstack([RHS_IID, q[:, None] * ORDERS, np.zeros((len(self.matched), 3))])
        coef = self.inverse @ rhs
        at_reference = evaluate(coef, D_REFERENCE).min(axis=1) >= -TOL
        candidates = np.concatenate(roots(coef), axis=1)
        candidates = np.column_stack([candidates, np.tile([0., D_REFERENCE, 1.], (len(coef), 1))])
        if get_bounds:
            objective = self.events @ coef
            linear = np.abs(objective[:, :, 2]) <= 1e-12
            stationary = -objective[:, :, 1] / (2 * np.where(linear, np.nan, objective[:, :, 2]))
            candidates = np.column_stack([candidates, stationary])
        candidates = np.where((candidates >= 0.) & (candidates <= 1.), candidates, np.nan)
        feasible = evaluate(coef[:, None, :, :], candidates[:, :, None]).min(axis=2) >= -TOL
        rare = feasible & (candidates <= D_REFERENCE + 1e-13)
        out = {"fixed_ok": bool(at_reference.any()), "rare_ok": bool(rare.any()), "free_ok": bool(feasible.any())}
        if not get_bounds:
            return out

        values = evaluate(objective[:, None, :, :], candidates[:, :, None])
        for mode, mask in (
            ("fixed", feasible & (np.abs(candidates - D_REFERENCE) <= 1e-13)),
            ("rare", rare),
            ("free", feasible),
        ):
            ix, jx = np.where(mask)
            if not len(ix):
                continue
            out[f"{mode}_d_min"] = candidates[ix, jx].min()
            out[f"{mode}_d_max"] = candidates[ix, jx].max()
            for h, name in enumerate(HORIZONS):
                region = values[ix, jx, h]
                for side, k in [("min", region.argmin()), ("max", region.argmax())]:
                    a, b = ix[k], jx[k]
                    rate = candidates[a, b]
                    mass = np.zeros(16)
                    mass[self.cells[a]] = evaluate(coef[a], rate)
                    if (mass.min() < -TOL or
                        not np.allclose(self.matrix @ mass, rhs @ [1., rate, rate**2], atol=2e-9, rtol=0)):
                        raise RuntimeError("Endpoint failed verification")
                    if abs(EVENTS[h] @ mass - region[k]) > 2e-9:
                        raise RuntimeError("Endpoint probability failed verification")
                    out[f"{mode}_p_{name}_{side}"] = region[k]
        return out


def independent_of_first_block(q):
    """Exact three-overlap solution with D2 independent of (H1, D1)."""
    q5, q10, qf = q
    r = (q5 + qf - q10) / q5
    if r <= 0 or r >= 1:
        return {"first_info_fixed_ok": False, "first_info_rare_ok": False}
    d = r / (M - r * DELTA)
    mu = 1 + d * DELTA
    p1 = q5 * mu / W
    high_first_loss = p1 * ALPHA
    low_first_loss = d - high_first_loss
    low_first_no_loss = 1 - d - p1 * (1 - ALPHA)
    hh = p1 * d
    hh_double = ALPHA * hh
    forward_at_zero = (qf * mu**2 - M * DELTA * hh_double) / W
    slope = M * DELTA / W
    if min(low_first_loss, low_first_no_loss) < -TOL:
        return {"first_info_fixed_ok": False, "first_info_rare_ok": False}
    # t is the mass P(L1,H2,D1=1,D2=1).
    # Bounds come from 0 <= the other two active L1 masses <= their capacities.
    nonloss_at_zero = (1 - ALPHA) * forward_at_zero
    nonloss_slope = (1 - ALPHA) * slope
    loss_at_zero = ALPHA * forward_at_zero - hh
    loss_slope = 1 + ALPHA * slope
    low = max(0., (nonloss_at_zero - low_first_no_loss * (1 - d)) / nonloss_slope,
              (loss_at_zero - low_first_no_loss * d) / loss_slope)
    high = min(low_first_loss * d, nonloss_at_zero / nonloss_slope, loss_at_zero / loss_slope)
    possible = low <= high + TOL
    out = {"first_info_fixed_ok": bool(possible and abs(d - D_REFERENCE) <= TOL),
           "first_info_rare_ok": bool(possible and d <= D_REFERENCE + TOL)}
    if possible:
        out["first_info_d"] = d
        for side, t in [("min", high), ("max", low)]:
            pf = forward_at_zero - t * slope
            for h, value in zip(HORIZONS, (p1, p1 + pf - hh, pf)):
                out[f"first_info_p_{h}_{side}"] = value
    return out


def main():
    solvers = {"no_overlap": Bounds(()), "block_overlap": Bounds((0, 2)),
               "all_overlap": Bounds((0, 1, 2))}
    sources = {"published_spot": ("q5", "q10"),
               "strict_spot": ("q5_strict", "q10_strict"),
               "fitted_spot": ("q5_fit", "q10_fit")}
    with (FOLDER / "hrr_rn_inputs.csv").open() as f:
        data = list(csv.DictReader(f))
    rows = []
    for source, fields in sources.items():
        for row in data:
            q = np.array([float(row[field]) for field in (*fields, "qf")])
            if (q < -TOL).any() or (q > 1 + TOL).any():
                raise ValueError("A pricing probability is outside [0,1]")
            out = dict(country=row["country"], date=row["date"], month=row["month"], source=source,
                       q_5y=q[0], q_10y=q[1], q_5y5y=q[2], null_tail=bool(min(q) <= 1e-12))
            for label, solver in solvers.items():
                bounds = solver.monthly(q, get_bounds=(label == "all_overlap"))
                out.update({f"{label}_{name}": bound for name, bound in bounds.items()})
            if not out["null_tail"]:
                out.update(independent_of_first_block(q))
            for mode in ("fixed", "rare", "free"):
                if out[f"all_overlap_{mode}_ok"] and not out[f"block_overlap_{mode}_ok"]:
                    raise RuntimeError("Feasibility must be monotone in the restrictions")
                if out[f"block_overlap_{mode}_ok"] and not out[f"no_overlap_{mode}_ok"]:
                    raise RuntimeError("Feasibility must be monotone in the restrictions")
            rows.append(out)
        print("Completed", source, flush=True)
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with (FOLDER / "monthly_bounds.csv").open("w") as f:
        out = csv.DictWriter(f, fieldnames=fields)
        out.writeheader()
        out.writerows(rows)


if __name__ == "__main__":
    main()
