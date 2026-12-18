#!/usr/bin/env python3
"""Compare the modERN TF map with ENCODE target records.

Normalize target names and compare mapped genes with the FlyBase IDs in
each record. For frame=object responses, pass --flybase-table to resolve
NCBI GeneIDs using the accession table's EntrezGene_ID column.

    python3 check_targets_against_encode.py encode_targets_dmel.json modern_tf_fbgn_map.tsv --flybase-table fbgn_NAseq_Uniprot_fb_2026_03.tsv.gz"""

import argparse
import collections
import csv
import gzip
import json
import re
import sys

FBGN = re.compile(r"FBgn\d{7}")


def norm(name):
    n = re.sub(r"-dmelanogaster$", "", name.strip())
    return re.sub(r"^eGFP-", "", n, flags=re.I)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("encode_json")
    ap.add_argument("map_tsv")
    ap.add_argument("--suggest-overrides", default=None, help="write the disagreements as lines for modern_tf_overrides.tsv (tf, fbgn, note)")
    ap.add_argument("--flybase-table", default=None, help="accession table with an EntrezGene_ID column, to translate ENCODE GeneIDs to FBgn")
    args = ap.parse_args()
    enc_path, map_path = args.encode_json, args.map_tsv
    entrez2fb = collections.defaultdict(set)
    if args.flybase_table:
        op = gzip.open if args.flybase_table.endswith(".gz") else open
        with op(args.flybase_table, "rt") as f:
            hdr = None
            for line in f:
                if line.startswith("#") or not line.strip():
                    if line.startswith("#") and "primary_FBgn" in line and "EntrezGene" in line:
                        hdr = [c.strip().lstrip("#").strip() for c in line.rstrip("\n").split("\t")]
                    continue
                if hdr is None:
                    continue
                c = line.rstrip("\n").split("\t")
                row = dict(zip(hdr, c))
                if row.get("organism_abbreviation") == "Dmel" and row.get("EntrezGene_ID", "").strip():
                    for e in re.split(r"[,;\s]+", row["EntrezGene_ID"].strip()):
                        if e:
                            entrez2fb[e].add(row["primary_FBgn#"])
        if not entrez2fb:
            sys.exit("[ERROR] no EntrezGene_ID values found in the FlyBase table (header with primary_FBgn# and EntrezGene_ID needed)")
    data = json.load(open(enc_path))
    objs = data.get("@graph", data if isinstance(data, list) else [])
    enc = collections.defaultdict(set)
    geneids = collections.defaultdict(set)
    seen = set()
    for o in objs:
        nm = o.get("name") or o.get("label")
        if not nm:
            continue
        key = norm(nm)
        seen.add(key)
        txt = json.dumps(o)
        enc[key] |= set(FBGN.findall(txt))
        gids = set(re.findall(r"GeneID:(\d+)", txt))
        for g in o.get("genes", []) or []:
            ref = g if isinstance(g, str) else (g.get("@id") or "")
            m = re.search(r"/genes/(\d+)/?", ref)
            if m:
                gids.add(m.group(1))
        geneids[key] |= gids
        for gid in gids:
            enc[key] |= entrez2fb.get(gid, set())
    if seen and not any(enc.values()):
        example = sorted(objs[0].keys()) if objs and isinstance(objs[0], dict) else []
        with_gid = sum(1 for v in geneids.values() if v)
        hint = ("rerun with --flybase-table (the FlyBase accession table) to translate them" if with_gid and not args.flybase_table
                else "use frame=embedded in the query (genes then carry their dbxrefs) and download again")
        sys.exit(f"[ERROR] {len(seen)} ENCODE targets were read but none resolves to a FlyBase id (FBgn...); {with_gid} of them carry NCBI GeneIDs.\n"
                 f"        fields of the first target: {example}\n        {hint}")
    rows = list(csv.DictReader(open(map_path), delimiter="\t"))
    agree, disagree, no_fbgn, not_in_encode, suggest, fewer = [], [], [], [], [], []
    for r in rows:
        tf, mapped_fbgn = r["tf"], r["fbgn"]
        if tf not in seen:
            not_in_encode.append(tf)
            continue
        if not enc[tf]:
            no_fbgn.append(tf)
            continue
        if r["needs_review"] == "yes" or not mapped_fbgn:
            suggest.append((tf, r["method"], sorted(enc[tf])))
            continue
        mapped_ids = {g for g in mapped_fbgn.split(";") if g}
        ok = mapped_ids <= enc[tf]
        (agree if ok else disagree).append((tf, mapped_fbgn, sorted(enc[tf]), r["method"]))
        if ok and mapped_ids != enc[tf]:
            fewer.append((tf, mapped_fbgn, sorted(enc[tf])))
    print(f"names in the map: {len(rows)} | ENCODE targets read: {len(seen)}")
    print(f"agree with ENCODE: {len(agree)} | DISAGREE: {len(disagree)} | no FBgn listed in ENCODE: {len(no_fbgn)} | name not found among ENCODE targets: {len(not_in_encode)}")
    by_method = collections.Counter(m for _, _, _, m in agree)
    print("agreement by method:", dict(by_method))
    if fewer:
        print(f"of the agreeing names, {len(fewer)} map to fewer genes than ENCODE lists (tf, mapped IDs, ENCODE IDs):")
        for t in fewer[:20]:
            print("  ", *t)
    if args.suggest_overrides and (disagree or suggest):
        with open(args.suggest_overrides, "w") as f:
            f.write("tf\tfbgn\tnote\n")
            for tf, mapped_fbgn, encode_ids, method in disagree:
                f.write(f"{tf}\t{';'.join(encode_ids)}\tENCODE target record (GeneID translated to FBgn through the FlyBase accession table); the map had {mapped_fbgn} by {method}\n")
            for tf, method, encode_ids in suggest:
                f.write(f"{tf}\t{';'.join(encode_ids)}\tENCODE target record (GeneID translated to FBgn through the FlyBase accession table); the map had no single gene ({method})\n")
        print(f"\nlines for the overrides file written to {args.suggest_overrides} (review them before use)")
    if disagree:
        print("\nDISAGREEMENTS (tf, mapped FBgn, ENCODE FBgn, method):")
        for d in disagree:
            print("  ", *d)
    if suggest:
        print("\nnames that need review, with ENCODE's FBgn:")
        for t in suggest:
            print("  ", *t)
    if no_fbgn:
        print("\nno FBgn in ENCODE:", ", ".join(no_fbgn[:20]) + (" ..." if len(no_fbgn) > 20 else ""))
    if not_in_encode:
        print("\nnot found among the ENCODE targets:", ", ".join(not_in_encode[:20]) + (" ..." if len(not_in_encode) > 20 else ""))


if __name__ == "__main__":
    main()
