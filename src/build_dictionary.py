"""Build the frozen sequence dictionary from OEIS stripped.gz / names.gz.

Rule (FREEZE.md section 4):
  * 8 named sequences (positive integers, primes, Fibonacci, lazy caterer, squares,
    triangular numbers, powers of 2, Catalan numbers), by OEIS id;
  * plus the first 200 OEIS sequences in A-number order that have at least 8 DISTINCT
    listed terms t with 1 <= t < 100;
  * union by A-number. All listed terms of each sequence are kept (as in stripped.gz).
Output: dictionary/dictionary.json (ids, names, terms, n_windows by length) + sha256 of inputs.

Run: python3 -I src/build_dictionary.py data/raw/oeis dictionary/dictionary.json
"""
import gzip
import hashlib
import json
import sys

NAMED = {
    "A000027": "positive integers",
    "A000040": "primes",
    "A000045": "Fibonacci",
    "A000124": "lazy caterer",
    "A000290": "squares",
    "A000217": "triangular numbers",
    "A000079": "powers of 2",
    "A000108": "Catalan numbers",
}
N_OEIS = 200
MIN_DISTINCT_BELOW_100 = 8


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_stripped(path):
    seqs = {}
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            aid, rest = line.split(" ", 1)
            terms = [int(x) for x in rest.strip().strip(",").split(",") if x != ""]
            seqs[aid] = terms
    return seqs


def read_names(path, wanted):
    out = {}
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            aid, _, name = line.rstrip("\n").partition(" ")
            if aid in wanted:
                out[aid] = name
    return out


def qualifies(terms):
    return len({t for t in terms if 1 <= t < 100}) >= MIN_DISTINCT_BELOW_100


def n_increasing_windows(terms, m):
    c = 0
    for j in range(len(terms) - m + 1):
        w = terms[j:j + m]
        if w[0] > 0 and all(w[i + 1] > w[i] for i in range(m - 1)):
            c += 1
    return c


def main(oeis_dir, out_path):
    stripped = f"{oeis_dir}/stripped.gz"
    names = f"{oeis_dir}/names.gz"
    seqs = read_stripped(stripped)
    ids_sorted = sorted(seqs)  # A-number order (zero-padded, so lexicographic == numeric)
    picked = []
    for aid in ids_sorted:
        if qualifies(seqs[aid]):
            picked.append(aid)
            if len(picked) == N_OEIS:
                break
    union = sorted(set(picked) | set(NAMED))
    nm = read_names(names, set(union))
    entries = []
    for aid in union:
        t = seqs[aid]
        entries.append({
            "id": aid,
            "name": nm.get(aid, ""),
            "named": aid in NAMED,
            "in_first_200": aid in picked,
            "terms": t,
            "n_windows": {m: n_increasing_windows(t, m) for m in range(3, 9)},
        })
    with gzip.open(stripped, "rt") as f:
        header = [next(f).strip() for _ in range(2)]
    doc = {
        "rule": ("8 named sequences + first 200 OEIS sequences (A-number order) with >= 8 distinct "
                 "listed terms in [1, 100); union by A-number; all listed terms kept"),
        "oeis_stripped_sha256": sha256(stripped),
        "oeis_names_sha256": sha256(names),
        "oeis_stripped_header": header,
        "last_of_first_200": picked[-1],
        "n_entries": len(entries),
        "license_note": "Sequence data from the OEIS (https://oeis.org), CC BY-SA 4.0.",
        "entries": entries,
    }
    with open(out_path, "w") as f:
        json.dump(doc, f, indent=1)
    print(len(entries), "entries; first-200 ends at", picked[-1],
          "; named outside first 200:", sorted(set(NAMED) - set(picked)))
    for m in range(3, 9):
        print("m=%d windows:" % m, sum(e["n_windows"][m] for e in entries),
              "sequences with >=1 window:", sum(e["n_windows"][m] > 0 for e in entries))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
