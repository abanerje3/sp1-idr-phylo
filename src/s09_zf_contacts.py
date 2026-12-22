#!/usr/bin/env python3
"""s09 -- are the DNA-contacting residues the conserved ones?

The reference protein usually has no structure in complex with DNA, so the
contacts cannot be read off its own coordinates.  This stage takes them from a
homologous C2H2-DNA co-crystal and transfers them by the zinc-finger register.

The transfer is exact rather than approximate because every C2H2 finger has the
same spacing from its second zinc-coordinating cysteine to its first histidine
(13 residues in both Zif268 and Sp1), and every DNA contact falls inside that
span.  The register is found with a regex on each sequence, not assumed.

This stage is specific to C2H2 zinc fingers.  s01-s08 are protein-agnostic;
this one applies only when the reference protein has fingers matching
C-x(2,4)-C-x(10,14)-H-x(3,5)-H.  Proteins with a different DNA-binding fold
need their own calibration structure and their own anchor.
"""
import argparse, csv, json, re, sys, urllib.request
from pathlib import Path

import numpy as np
import yaml
from scipy.stats import mannwhitneyu

C2H2 = re.compile(r"C.{2,4}C.{10,14}H.{3,5}H")
AA3 = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
       "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
       "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
       "TYR": "Y", "VAL": "V"}
DNA = {"DA", "DC", "DG", "DT", "DU"}


def fetch_cif(pdb_id, cache_dir):
    """The mmCIF for one PDB entry, cached on disk."""
    cache_dir.mkdir(parents=True, exist_ok=True)
    path = cache_dir / f"{pdb_id.lower()}.cif"
    if not path.exists():
        url = f"https://files.rcsb.org/download/{pdb_id.upper()}.cif"
        with urllib.request.urlopen(url, timeout=60) as r:
            path.write_bytes(r.read())
    return path


def parse_atom_site(path):
    """Atoms from an mmCIF, reading the loop header rather than fixed columns."""
    cols, atoms, in_loop = [], [], False
    for line in path.read_text().splitlines():
        if line.startswith("_atom_site."):
            cols.append(line.strip().split(".", 1)[1])
            in_loop = True
            continue
        if in_loop:
            if line.startswith(("#", "loop_", "_")) or not line.strip():
                break
            f = line.split()
            if len(f) != len(cols):
                continue
            atoms.append(dict(zip(cols, f)))
    if not cols:
        sys.exit(f"{path.name}: no _atom_site loop")
    return atoms


def contacts(atoms, cutoff):
    """(protein chain, {residue number}) for residues within cutoff of DNA."""
    prot, dna = {}, []
    for a in atoms:
        if a.get("group_PDB") != "ATOM":
            continue
        xyz = (float(a["Cartn_x"]), float(a["Cartn_y"]), float(a["Cartn_z"]))
        comp, ch = a["label_comp_id"], a["auth_asym_id"]
        if comp in AA3:
            prot.setdefault(ch, []).append((int(a["auth_seq_id"]), comp, xyz))
        elif comp in DNA:
            dna.append(xyz)
    if not prot or not dna:
        sys.exit("need both a protein chain and DNA in the reference structure")
    chain = max(prot, key=lambda c: len({r for r, _, _ in prot[c]}))
    P = np.array([x for _, _, x in prot[chain]])
    D = np.array(dna)
    near = (np.linalg.norm(P[:, None, :] - D[None, :, :], axis=-1) < cutoff).any(1)
    nums = [n for n, _, _ in prot[chain]]
    seq = {}
    for n, c, _ in prot[chain]:
        seq.setdefault(n, AA3[c])
    order = sorted(seq)
    return chain, {nums[i] for i in np.nonzero(near)[0]}, \
        "".join(seq[n] for n in order), order


def register(seq, numbering):
    """(second Cys, first His, last His) per finger, in the given numbering."""
    out = []
    for m in C2H2.finditer(seq):
        g, s = m.group(), m.start()
        ci = [i for i, ch in enumerate(g) if ch == "C"][:2]
        hi = [i for i, ch in enumerate(g) if ch == "H"][-2:]
        out.append((numbering[s + ci[1]], numbering[s + hi[0]],
                    numbering[s + hi[1]]))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--config", required=True)
    ap.add_argument("--cutoff", type=float, default=None)
    a = ap.parse_args()
    cfg = yaml.safe_load(open(a.config))
    root = Path(a.config).resolve().parent.parent
    data, res = root / "data", root / "results"
    zf = cfg.get("zf_contacts", {})
    pdb_id = zf.get("reference_pdb", "1AAY")
    cutoff = a.cutoff if a.cutoff is not None else zf.get("cutoff_angstrom", 4.0)

    cif = fetch_cif(pdb_id, data / "pdb")
    atoms = parse_atom_site(cif)
    chain, near, ref_seq, ref_nums = contacts(atoms, cutoff)
    ref_reg = register(ref_seq, ref_nums)
    print(f"{pdb_id}: chain {chain}, {len(ref_nums)} residues, "
          f"{len(near)} within {cutoff} A of DNA, {len(ref_reg)} C2H2 fingers")
    if not ref_reg:
        sys.exit(f"{pdb_id} chain {chain}: no C2H2 register found")
    spacing = {h1 - c2 for c2, h1, _ in ref_reg}
    print(f"  reference C2->H1 spacing: {sorted(spacing)}")

    per_finger = [{n - c2 for n in near if c2 - 8 <= n <= h2}
                  for c2, _, h2 in ref_reg]
    core = sorted(set.intersection(*per_finger))
    union = sorted(set.union(*per_finger))
    print(f"  contact offsets: core {core}, union {union}")

    orth = json.loads((data / "orthologs.json").read_text())
    ref_name = cfg["reference"]["species"]
    seq = orth["records"][ref_name]["seq"]
    regions = [tuple(r) for r in json.loads((data / "regions.json").read_text())]
    pat = zf.get("region_pattern", "C2H2")
    fingers = []
    for lo, hi, nm in regions:
        if pat not in nm:
            continue
        r = register(seq[lo - 1:hi], list(range(lo, hi + 1)))
        if len(r) != 1:
            print(f"  {nm}: {len(r)} registers found, skipped")
            continue
        fingers.append((nm, lo, hi) + r[0])
    if not fingers:
        sys.exit(f"no regions matching {pat!r} with a readable C2H2 register")
    tgt_spacing = {h1 - c2 for _, _, _, c2, h1, _ in fingers}
    print(f"  target C2->H1 spacing:    {sorted(tgt_spacing)}")
    if tgt_spacing != spacing:
        print("  WARNING: spacings differ; the offset transfer is not exact")

    rates = {int(r["ref_pos"]): r for r in
             csv.DictReader(open(res / "site_rates.csv"))}
    recs = []
    for nm, lo, hi, c2, h1, h2 in fingers:
        for p in range(lo, hi + 1):
            r = rates.get(p)
            if not r or not r["site_rate"]:
                continue
            o = p - c2
            cls = ("Zn" if p in (c2, h1, h2) or (r["aa"] == "C" and o < 0)
                   else "interface" if o in union else "scaffold")
            recs.append({"ref_pos": p, "aa": r["aa"], "finger": nm,
                         "register_offset": o, "class": cls,
                         "core_contact": int(o in core),
                         "site_rate": float(r["site_rate"]),
                         "invariant": int(r["invariant"])})

    out = res / "zf_contact_sites.csv"
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(recs[0]))
        w.writeheader()
        w.writerows(recs)
    print(f"\nwrote {out.relative_to(root)}  ({len(recs)} positions)")

    def rate(**kw):
        return [x["site_rate"] for x in recs
                if all(x[k] == v for k, v in kw.items())]

    sca = rate(**{"class": "scaffold"})
    print(f"\n{'class':10s} {'n':>4s} {'mean':>7s} {'median':>7s} {'inv%':>6s} "
          f"{'p vs scaffold':>14s}")
    for c in ("Zn", "interface", "scaffold"):
        v = rate(**{"class": c})
        iv = 100 * np.mean([x["invariant"] for x in recs if x["class"] == c])
        p = "" if c == "scaffold" else f"{mannwhitneyu(v, sca)[1]:.4f}"
        print(f"{c:10s} {len(v):4d} {np.mean(v):7.3f} {np.median(v):7.3f} "
              f"{iv:5.0f}% {p:>14s}")

    print(f"\n{'finger':16s} " + " ".join(f"{c:>10s}" for c in
                                          ("Zn", "interface", "scaffold")))
    for nm, *_ in fingers:
        cells = []
        for c in ("Zn", "interface", "scaffold"):
            v = rate(finger=nm, **{"class": c})
            cells.append(f"{np.mean(v):.3f}" if v else "-")
        print(f"{nm:16s} " + " ".join(f"{c:>10s}" for c in cells))


if __name__ == "__main__":
    main()
