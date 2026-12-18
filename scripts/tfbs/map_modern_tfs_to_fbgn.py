#!/usr/bin/env python3
"""Map modERN targets to FlyBase gene IDs using Dmel symbols and synonyms.

Exact symbols take precedence over Greek-letter variants, synonyms and
case-insensitive matches. Curated overrides take precedence over all tiers.
Separate multiple gene IDs with semicolons in the fbgn column.

The output columns are tf, fbgn, current_symbol, method and needs_review.
Use --review-out to inspect evidence for ambiguous synonyms, unresolved
names and case-insensitive matches. See section 1 of the TFBS runbook
for the input tables and the ENCODE cross-check."""

import argparse
import collections
import csv
import gzip
import re
import sys

GREEK = {"α": "alpha", "β": "beta", "γ": "gamma", "δ": "delta"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--names", required=True)
    ap.add_argument("--flybase-table", required=True)
    ap.add_argument("--synonym-file", default=None, help="FlyBase fb_synonym_*.tsv(.gz); enables the synonym tiers")
    ap.add_argument("--out", default="modern_tf_fbgn_map.tsv")
    ap.add_argument("--overrides", default=None, help="TSV with header tf, fbgn, note: names resolved by hand (method curated)")
    ap.add_argument("--review-out", default=None, help="write the evidence for the names that need review")
    a = ap.parse_args()

    names = [l.rstrip("\n") for l in open(a.names) if l.strip()]
    sym2fb, fb2sym = collections.defaultdict(set), {}
    opener = gzip.open if a.flybase_table.endswith(".gz") else open
    with opener(a.flybase_table, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            c = line.rstrip("\n").split("\t")
            if len(c) > 2 and c[1] == "Dmel" and c[2].startswith("FBgn"):
                sym2fb[c[0]].add(c[2])
                fb2sym[c[2]] = c[0]
    if not sym2fb:
        sys.exit("[ERROR] no Dmel rows found in the FlyBase table")
    low = collections.defaultdict(set)
    for s, g in sym2fb.items():
        low[s.lower()] |= g
    syn, syn_cur = collections.defaultdict(set), {}
    all_rows = []        # (id, current symbol, full name, full-name synonyms, symbol synonyms) of every Dmel row, for --review-out
    if a.synonym_file:
        op = gzip.open if a.synonym_file.endswith(".gz") else open
        with op(a.synonym_file, "rt") as f:
            for line in f:
                if line.startswith("#") or not line.strip():
                    continue
                c = line.rstrip("\n").split("\t")
                if len(c) >= 6 and c[1] == "Dmel":
                    all_rows.append((c[0], c[2], c[3], c[4], c[5]))
                if len(c) < 6 or c[1] != "Dmel" or not c[0].startswith("FBgn"):
                    continue
                syn_cur[c[0]] = c[2]
                for sname in c[5].split("|"):
                    if sname.strip():
                        syn[sname.strip()].add(c[0])
        if not syn:
            sys.exit("[ERROR] no Dmel FBgn rows with synonyms found in the synonym file")
    # The synonym table also covers genes without accessions.
    tbl_syms = set(sym2fb)
    for g_, sym_ in syn_cur.items():
        if sym_ not in sym2fb:
            sym2fb[sym_].add(g_)
    low = collections.defaultdict(set)
    for s_, g2_ in sym2fb.items():
        low[s_.lower()] |= g2_

    ov = {}
    if a.overrides:
        with open(a.overrides) as f:
            rd = csv.DictReader(f, delimiter="\t")
            for r in rd:
                genes = [g.strip() for g in r["fbgn"].split(";") if g.strip()]
                if not genes:
                    sys.exit(f"[ERROR] override for {r['tf']}: no gene given")
                for g in genes:
                    if g not in fb2sym and g not in syn_cur:
                        sys.exit(f"[ERROR] override for {r['tf']}: {g} is not a Dmel gene in the accession table or the synonym file")
                ov[r["tf"].strip()] = ";".join(genes)
        unknown = [t for t in ov if t not in names]
        if unknown:
            print(f"[warning] override name(s) not in the names file: {unknown}", file=sys.stderr)

    rows, cnt = [], collections.Counter()
    for n in names:
        fb = method = None
        if len(sym2fb.get(n, ())) == 1:
            fb = next(iter(sym2fb[n]))
            method = "exact" if n in tbl_syms else "exact_synfile"
        else:
            t = n
            for g, w in GREEK.items():
                t = t.replace(g, w)
            if t != n and len(sym2fb.get(t, ())) == 1:
                fb, method = next(iter(sym2fb[t])), "greek_ascii"
            elif len(syn.get(n, ())) == 1:
                fb, method = next(iter(syn[n])), "synonym"
            elif len(syn.get(n, ())) > 1:
                method = "synonym_ambiguous"
            elif len(low.get(n.lower(), ())) == 1:
                # FlyBase symbols can differ only by case, e.g. h (hairy) and H (Hairless).
                fb, method = next(iter(low[n.lower()])), "case_insensitive"
        if n in ov:
            fb, method = ov[n], "curated"
        if fb is None and method != "synonym_ambiguous":
            method = "unresolved"
        review = "yes" if method in ("unresolved", "synonym_ambiguous", "case_insensitive") else "no"
        cur_sym = ";".join((fb2sym.get(g) or syn_cur.get(g, "")) for g in fb.split(";")) if fb else ""
        rows.append((n, fb or "", cur_sym, method, review))
        cnt[method] += 1
    with open(a.out, "w") as f:
        f.write("tf\tfbgn\tcurrent_symbol\tmethod\tneeds_review\n")
        for r in rows:
            f.write("\t".join(r) + "\n")
    print(f"[ok] {len(names)} names -> {a.out}: " + ", ".join(f"{k} {v}" for k, v in cnt.most_common()), file=sys.stderr)
    print(f"[info] names needing review: {sum(1 for r in rows if r[4]=='yes')}", file=sys.stderr)
    if a.review_out:
        need = {r[0]: r[3] for r in rows if r[4] == "yes"}
        cur2fb = {sym: g for g, sym in syn_cur.items()}
        found = []
        for name, method in need.items():
            for rid, cur, full, fsyn, ssyn in all_rows:
                stoks, ftoks = [t for t in ssyn.split("|") if t], [t for t in fsyn.split("|") if t]
                if rid.startswith("FBgn"):
                    if cur == name:
                        found.append((name, method, rid, cur, full, "current_symbol"))
                    elif name in stoks:
                        found.append((name, method, rid, cur, full, "symbol_synonym"))
                    elif name in ftoks or full == name:
                        found.append((name, method, rid, cur, full, "fullname_synonym"))
                elif any(t == name or t.startswith(name + "-") for t in stoks) or cur.startswith(name + "-"):
                    gene = cur2fb.get(re.sub(r"-[PR][A-Z]+$", "", cur), "")
                    found.append((name, method, gene, re.sub(r"-[PR][A-Z]+$", "", cur), "", f"transcript_or_protein {rid} {cur}"))
        with open(a.review_out, "w") as f:
            f.write("tf\tmethod\tcandidate_fbgn\tcurrent_symbol\tcurrent_fullname\tfound_in\n")
            for r in found:
                f.write("\t".join(r) + "\n")
        without = [n for n in need if not any(r[0] == n for r in found)]
        print(f"[info] evidence for {len(need) - len(without)} of {len(need)} names written to {a.review_out}"
              + (f"; nothing found for: {', '.join(without)}" if without else ""), file=sys.stderr)
    dup = collections.Counter(g for r in rows for g in r[1].split(";") if g)
    d = [g for g, c in dup.items() if c > 1]
    if d:
        print(f"[warning] {len(d)} gene(s) reached by more than one name: {d[:5]}", file=sys.stderr)


if __name__ == "__main__":
    main()
