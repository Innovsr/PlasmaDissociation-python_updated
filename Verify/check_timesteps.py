
#!/usr/bin/env python3

"""
Analyse BOMD xyz.all trajectory files to determine
whether additional propagation may be necessary.

Features:
    - Recursive search for xyz.all files
    - Individual trajectory analysis
    - Automatic initial bond identification
    - Persistent bond-breaking detection
    - Sustained bond elongation detection
    - First and last dissociation times
    - Fragment distribution analysis
    - CF2 fragment counting
    - Identification of incomplete trajectories
    - Overall timestep recommendation

No external Python packages are required.
"""

import argparse
import csv
import math
import re
import statistics as st

from pathlib import Path
from collections import Counter


# ============================================================
# 1. INPUT PARAMETERS
# ============================================================

p = argparse.ArgumentParser(description=__doc__)

p.add_argument("root", type=Path)

p.add_argument("--target", type=float, required=True)

p.add_argument(
    "--units",
    choices=["bohr", "angstrom"],
    default="bohr"
)

p.add_argument("--late-fraction", type=float, default=0.20)
p.add_argument("--late-limit", type=float, default=0.05)

p.add_argument("--threshold-bohr", type=float, default=5.0)
p.add_argument("--persist", type=int, default=3)

p.add_argument("--stretch-ratio", type=float, default=1.30)
p.add_argument("--growth-bohr", type=float, default=0.30)

p.add_argument(
    "--output",
    type=Path,
    default=Path("timestep_analysis")
)

a = p.parse_args()

if not (
    a.target > 0
    and 0 < a.late_fraction < 1
    and 0 <= a.late_limit <= 1
    and a.persist >= 1
    and a.threshold_bohr > 0
    and a.stretch_ratio > 1
    and a.growth_bohr > 0
):
    p.error("Invalid parameters")


# ============================================================
# 2. CONSTANTS AND COVALENT RADII
# ============================================================

BOHR_TO_ANGSTROM = 0.529177210903

scale = (
    1.0 if a.units == "bohr"
    else 1.0 / BOHR_TO_ANGSTROM
)

# Covalent radii in Angstrom

radii = {
    "C": 0.76,
    "H": 0.31,
    "F": 0.57,
    "O": 0.66,
    "N": 0.71,
    "Cl": 1.02,
    "Br": 1.20,
    "S": 1.05
}


# ============================================================
# 3. READ XYZ.ALL FILE
# ============================================================

def frames(path):

    t = None
    atoms = {}

    with path.open() as f:

        for line in f:

            s = line.strip()

            if not s:
                continue

            # Read timestep header

            m = re.fullmatch(
                r"Timestep:\s*([\d.eE+-]+)",
                s
            )

            if m:

                if t is not None:
                    raise ValueError(
                        "Missing frame separator"
                    )

                t = float(m[1])
                atoms = {}

                continue

            # End of geometry frame

            if set(s) == {"-"}:

                if t is not None:

                    if not atoms:
                        raise ValueError("Empty frame")

                    yield t, atoms

                    t = None

                continue

            if t is None:
                raise ValueError(
                    "Unexpected line: " + s
                )

            # Atom index, element and coordinates

            i, e, x, y, z = s.split()

            i = int(i)

            if i in atoms:
                raise ValueError(
                    "Duplicate atom index"
                )

            xyz = tuple(
                float(v) * scale
                for v in (x, y, z)
            )

            if not all(map(math.isfinite, xyz)):
                raise ValueError(
                    "Nonfinite coordinate"
                )

            atoms[i] = (e, xyz)

    if t is not None:

        raise ValueError(
            "Unterminated final frame; "
            "retry after write completes"
        )


# ============================================================
# 4. IDENTIFY MOLECULAR FRAGMENTS
# ============================================================

def fragments(sym, active):

    groups = [{i} for i in sym]

    # Connected atoms belong to the same fragment

    for i, j in active:

        x = next(g for g in groups if i in g)
        y = next(g for g in groups if j in g)

        if x is not y:

            x.update(y)
            groups.remove(y)

    out = Counter()

    for g in groups:

        c = Counter(sym[i] for i in g)

        if "C" in c:

            order = sorted(
                c,
                key=lambda s: (
                    0 if s == "C"
                    else 1 if s == "H"
                    else 2,
                    s
                )
            )

        else:

            order = sorted(c)

        formula = "".join(
            s + (str(c[s]) if c[s] > 1 else "")
            for s in order
        )

        out[formula] += 1

    return out


def fmt(c):

    return "; ".join(
        f"{k}:{v}"
        for k, v in sorted(c.items())
    )


# ============================================================
# 5. ANALYSE INDIVIDUAL TRAJECTORY
# ============================================================

def analyse(path):

    it = frames(path)

    start, atoms = next(it)

    sym = {
        i: v[0]
        for i, v in atoms.items()
    }

    ids = sorted(sym)

    # --------------------------------------------------------
    # Calculate distance between two atoms
    # --------------------------------------------------------

    def dist(at, b):

        return math.dist(
            at[b[0]][1],
            at[b[1]][1]
        )

    # --------------------------------------------------------
    # Identify original bonds from the initial geometry
    # --------------------------------------------------------

    initial = {}

    for i in ids:

        for j in ids:

            if i >= j:
                continue

            d = dist(atoms, (i, j))

            cutoff = 1.25 * (
                radii[sym[i]] + radii[sym[j]]
            )

            if d * BOHR_TO_ANGSTROM <= cutoff:

                initial[(i, j)] = d

    if not initial or start != 0:

        raise ValueError(
            "No inferred bonds or trajectory "
            "does not start at zero"
        )

    active = set(initial)

    history = {
        b: [(start, d)]
        for b, d in initial.items()
    }

    runs = {
        b: []
        for b in initial
    }

    events = []

    last = start
    n = 1

    boundary = a.target * (
        1 - a.late_fraction
    )

    early = fragments(sym, active)

    # --------------------------------------------------------
    # Read all subsequent trajectory frames
    # --------------------------------------------------------

    for t, at in it:

        current_sym = {
            i: v[0]
            for i, v in at.items()
        }
        # Check atom identities
        if current_sym != sym:
            raise ValueError(
                f"Changed atom identities at timestep {t}"
            )
        
        # Ignore repeated timesteps
        if t == last:
            continue
        
        # Detect backward timesteps
        if t < last:
            raise ValueError(
                f"Backward timestep: {last} -> {t}"
            )

#        if t <= last or current_sym != sym:
#
#            raise ValueError(
#                "Nonmonotonic time or "
#                "changed atom identities"
#            )

        if t > a.target:
            break

        last = t
        n += 1

        # Monitor all original bonds

        for b in initial:

            d = dist(at, b)

            history[b].append((t, d))

            if b not in active:
                continue

            # Check dissociation threshold

            if d >= a.threshold_bohr:

                runs[b].append(t)

            else:

                runs[b].clear()

            # Confirm persistent dissociation

            if len(runs[b]) >= a.persist:

                events.append({
                    "file": str(path),
                    "atom1": b[0],
                    "atom2": b[1],
                    "bond": (
                        sym[b[0]] + "-" + sym[b[1]]
                    ),
                    "onset": runs[b][0],
                    "confirmed": t
                })

                active.remove(b)

        # Fragment population before final window

        if t <= boundary:

            early = fragments(sym, active)

    # --------------------------------------------------------
    # Check trajectory completion
    # --------------------------------------------------------

    complete = last >= a.target

    local_boundary = last * (
        1 - a.late_fraction
    )

    bonds = []
    flags = []

    # ========================================================
    # 6. INDIVIDUAL BOND ELONGATION ANALYSIS
    # ========================================================

    for b, h in history.items():

        late = [
            (t, d)
            for t, d in h
            if t >= local_boundary
        ]

        m = len(late)

        final = h[-1][1]

        growth = ""
        slope = ""
        positive = ""

        if b not in active:

            status = "BROKEN"

        else:

            status = "NO_FLAG"

        # Bond has crossed threshold but is not
        # yet confirmed as persistently broken

        if b in active and runs[b]:

            status = "PENDING_BREAK"

        # At least six frames are required

        if m >= 6:

            # Divide final window into three sections

            k = m // 3

            first = st.mean(
                d for t, d in late[:k]
            )

            mid = st.mean(
                d for t, d in late[k:-k]
            )

            end = st.mean(
                d for t, d in late[-k:]
            )

            growth = end - first

            # Linear regression of distance against time

            ts = [t for t, d in late]
            ds = [d for t, d in late]

            tm = st.mean(ts)
            dm = st.mean(ds)

            numerator = sum(
                (t - tm) * (d - dm)
                for t, d in late
            )

            denominator = sum(
                (t - tm) ** 2
                for t in ts
            )

            slope = numerator / denominator

            # Fraction of successive frames
            # showing increasing bond distance

            positive = sum(
                y > x
                for x, y in zip(ds, ds[1:])
            ) / (m - 1)

            # Criteria for sustained bond elongation

            if (
                status == "NO_FLAG"
                and end >= a.stretch_ratio * initial[b]
                and growth >= a.growth_bohr
                and first < mid < end
                and slope > 0
                and final >= mid
            ):

                status = "SUSTAINED_STRETCH"

        elif status == "NO_FLAG":

            status = "INSUFFICIENT_WINDOW"

        label = (
            f"{b[0]}{sym[b[0]]}-"
            f"{b[1]}{sym[b[1]]}"
        )

        if status in (
            "PENDING_BREAK",
            "SUSTAINED_STRETCH"
        ):

            flags.append(label + ":" + status)

        bonds.append({
            "file": str(path),
            "bond": label,
            "initial_bohr": initial[b],
            "final_bohr": final,
            "max_bohr": max(d for t, d in h),
            "late_growth_bohr": growth,
            "slope_bohr_per_time": slope,
            "positive_increment_fraction": positive,
            "late_frames": m,
            "status": status
        })

    # ========================================================
    # 7. FINAL TRAJECTORY RECOMMENDATION
    # ========================================================

    final = fragments(sym, active)

    late_break = any(
        e["confirmed"] > local_boundary
        for e in events
    )

    changed = early != final if complete else ""

    if not complete:

        decision = "INCOMPLETE"

    elif late_break or flags or changed:

        decision = "EXTEND_CANDIDATE"

    elif any(
        b["status"] == "INSUFFICIENT_WINDOW"
        for b in bonds
    ):

        decision = "INSUFFICIENT_DATA"

    else:

        decision = "NO_LATE_WARNING"

    row = {
        "file": str(path),
        "end": last,
        "frames": n,
        "remaining": max(0, a.target - last),
        "complete": complete,

        "first_break": min(
            (e["onset"] for e in events),
            default=""
        ),

        "last_break": max(
            (e["onset"] for e in events),
            default=""
        ),

        "breaks": len(events),
        "late_break": late_break,
        "stretch_or_pending": "; ".join(flags),
        "fragment_changed": changed,
        "cf2_final": final["CF2"],
        "fragments": fmt(final),
        "decision": decision
    }

    return row, bonds, events, early, final


# ============================================================
# 8. SEARCH ALL TRAJECTORY FILES
# ============================================================

rows = []
bonds = []
events = []
errors = []

early = Counter()
final = Counter()

if a.root.is_file():

    paths = [a.root]

else:

    paths = sorted(
        a.root.rglob("xyz.all")
    )

print("=" * 60)
print("BOMD TIMESTEP ANALYSIS")
print("=" * 60)

print(f"Trajectory files found: {len(paths)}")
print(f"Target timestep: {a.target}")
print(f"Coordinate units: {a.units}")
print(f"Bond-breaking threshold: {a.threshold_bohr} Bohr")
print()


for index, path in enumerate(paths, start=1):

    print(
        f"[{index}/{len(paths)}] "
        f"Analysing {path}"
    )

    try:

        r, b, e, x, y = analyse(path)

        rows.append(r)
        bonds.extend(b)
        events.extend(e)

        # Ensemble comparison uses completed
        # trajectories only

        if r["complete"]:

            early.update(x)
            final.update(y)

        print(
            f"    End: {r['end']} | "
            f"Breaks: {r['breaks']} | "
            f"{r['decision']}"
        )

    except (
        ValueError,
        KeyError,
        OSError,
        StopIteration
    ) as exc:

        errors.append(f"{path}: {exc}")

        print(f"    ERROR: {exc}")


# ============================================================
# 9. WRITE OUTPUT FILES
# ============================================================

a.output.mkdir(
    parents=True,
    exist_ok=True
)


def write(name, data, fields):

    with (a.output / name).open(
        "w",
        newline=""
    ) as f:

        w = csv.DictWriter(
            f,
            fieldnames=fields.split()
        )

        w.writeheader()
        w.writerows(data)


# Individual trajectory results

write(
    "trajectories.csv",
    rows,
    "file end frames remaining complete "
    "first_break last_break breaks late_break "
    "stretch_or_pending fragment_changed "
    "cf2_final fragments decision"
)


# Individual bond results

write(
    "bond_analysis.csv",
    bonds,
    "file bond initial_bohr final_bohr max_bohr "
    "late_growth_bohr slope_bohr_per_time "
    "positive_increment_fraction late_frames status"
)


# Individual dissociation events

write(
    "events.csv",
    events,
    "file atom1 atom2 bond onset confirmed"
)


# Fragment population comparison

write(
    "fragment_counts.csv",

    [
        {
            "fragment": k,
            "early": early[k],
            "final": final[k]
        }

        for k in sorted(
            early.keys() | final.keys()
        )
    ],

    "fragment early final"
)


# ============================================================
# 10. ENSEMBLE SUMMARY
# ============================================================

c = Counter(
    r["decision"]
    for r in rows
)

n = sum(
    r["complete"]
    for r in rows
)

flagged = c["EXTEND_CANDIDATE"]

lines = [
    "=" * 60,
    "BOMD TIMESTEP ANALYSIS SUMMARY",
    "=" * 60,

    f"Files found: {len(paths)}",
    f"Completed trajectories: {n}",
    f"Incomplete trajectories: {c['INCOMPLETE']}",
    f"Errors: {len(errors)}",

    "",
    "TRAJECTORY CLASSIFICATION",
    "-" * 60,

    f"No late warning: {c['NO_LATE_WARNING']}",
    f"Extension candidates: {flagged}",
    f"Insufficient data: {c['INSUFFICIENT_DATA']}",

    "",
    "CF2 FRAGMENT ANALYSIS",
    "-" * 60,

    f"CF2 at late-window start: {early['CF2']}",
    f"CF2 at trajectory end: {final['CF2']}",

    "",
    "OVERALL RECOMMENDATION",
    "-" * 60
]

if n:

    lines.append(
        f"Flagged completed trajectories: "
        f"{flagged}/{n} ({flagged/n:.1%})"
    )

if not n or c["INSUFFICIENT_DATA"] or errors:

    lines.append(
        "Insufficient or problematic data: "
        "review before deciding."
    )

if n and flagged / n > a.late_limit:

    lines.append(
        "EXTENSION RECOMMENDED: "
        "Extend a representative subset "
        "and reassess ensemble convergence."
    )

elif n:

    lines.append(
        "FEW LATE WARNINGS: "
        "Validate with a representative extension "
        "before claiming convergence."
    )

if n < 30:

    lines.append(
        "WARNING: Small completed ensemble. "
        "Statistical uncertainty is substantial."
    )

if errors:

    lines.append("")
    lines.append("FILE ERRORS")
    lines.append("-" * 60)

    lines += errors

lines.append("=" * 60)

(a.output / "summary.txt").write_text(
    "\n".join(lines) + "\n"
)

print()
print("\n".join(lines))

print()
print(f"Results saved in: {a.output.resolve()}")

