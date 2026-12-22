#!/usr/bin/env python3
"""
Step 5, stage A (v4): choose the JASPAR motifs that belong to D. melanogaster and
resolve each one to FlyBase gene IDs (FBgn), reconciling independent routes.

Why v4: the v3 filter tested membership against the UniProt reference-proteome list and
wrongly dropped 40 of 357 motifs (unreviewed accessions, a renamed gene, an entry
with no accession). The synonym pickle was not usable either (it contains non-Dmel genes).

Routes, per motif (TRANSFAC entry: AC, ID symbol, 'CC uniprot_ids'):
  A  accession -> FBgn   UniProt idmapping, by_organism file (DROME_7227_idmapping.dat.gz),
                         rows whose ID type is 'FlyBase'. Covers unreviewed entries.
  B  accession -> FBgn   FlyBase 'FBgn-Major Accessions' table (fbgn_NAseq_Uniprot_fb_*.tsv.gz),
                         Dmel rows only. Used as a cross-check and to fill gaps in A.
  C  symbol -> FBgn      CURRENT Dmel symbol from the same FlyBase table, exact case.
                         Dimers such as EcR::usp are split on '::'. Old synonyms are NOT resolved.

Status per motif (acc = FBgn set from A and B, sym = FBgn set from C):
  agree        acc and sym both resolved and one contains the other
  acc_only     accession route only (e.g. renamed gene: Bteb2 -> Klf15)
  symbol_sibling  symbol route only, but another version of the same JASPAR matrix (same
                  base ID, e.g. MA0085.1 for MA0085.2) is accepted with the same FBgn
                  (e.g. Su(H): its TRANSFAC entry has no accession)
  symbol_only  symbol route only and no such sibling; the symbol is the only evidence
  disagree     both resolved, no containment  -> never accepted, listed for review
  none         nothing resolved               -> never accepted, listed for review

Manual decisions: --overrides FILE (TSV with header 'matrix_id<TAB>fbgns<TAB>note') replaces the
FBgn set of a motif and gives it the status 'curated', which is always accepted. Use it only
when you have evidence about which gene the matrix really represents, and write that evidence
in 'note' (it is copied into dmel_motif_status.tsv). FBgn IDs are checked against the Dmel
rows of the FlyBase table; an unknown ID is an error.

OPEN DESIGN DECISION: which statuses to accept. --accept defaults to
'agree,acc_only,symbol_sibling'. The sibling rule assumes that versions of one JASPAR matrix
describe the same TF in the same species; this is an inference, not checked in JASPAR.
'symbol_only' stays opt-in: with no accession and no sibling, a non-Dmel insect motif whose
symbol equals a Dmel symbol could be accepted by mistake.

Outputs:
  --out          MEME file with the accepted motifs (name must end in .meme: getDiff reads
                 the format by extension). Validated with the same regexes as MotifDiff.
  --map-out      dmel_motif_map.tsv   accepted motifs, input for the adapter
  --status-out   dmel_motif_status.tsv  ALL motifs, status, FBgn sets and which route gave what
"""
import argparse, collections, csv, gzip, re, sys


def open_text(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p)


def parse_transfac(path):
    out, ac, sym, ups = [], None, None, []
    with open_text(path) as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith("AC "):
                ac, sym, ups = line[3:].strip(), None, []
            elif line.startswith("ID "):
                sym = line[3:].strip()
            elif line.startswith("CC uniprot_ids:"):
                ups = [x.strip() for x in line[len("CC uniprot_ids:"):].split(";") if x.strip()]
            elif line.strip() == "//":
                if ac is not None:
                    out.append({"matrix_id": ac, "symbol": sym or "", "uniprot": ups})
                ac, sym, ups = None, None, []
    return out


def load_idmapping(path, wanted):
    """Route A. Rows: accession <TAB> ID type <TAB> ID."""
    acc2fb, n_rows = collections.defaultdict(set), 0
    with open_text(path) as f:
        for line in f:
            c = line.rstrip("\n").split("\t")
            if len(c) >= 3 and c[1] == "FlyBase" and c[0] in wanted and c[2].startswith("FBgn"):
                acc2fb[c[0]].add(c[2]); n_rows += 1
    return acc2fb, n_rows


def load_flybase_table(path, wanted, organism="Dmel"):
    """Route B (accession -> FBgn) and Route C (current symbol -> FBgn). Columns located by name."""
    with open_text(path) as f:
        lines = f.readlines()
    hdr = None
    for i, line in enumerate(lines):
        low = [c.strip().lstrip("#").strip().lower() for c in line.rstrip("\n").split("\t")]
        sy = next((j for j, c in enumerate(low) if c.startswith("gene_symbol")), None)
        og = next((j for j, c in enumerate(low) if c.startswith("organism")), None)
        fb = next((j for j, c in enumerate(low) if c.startswith("primary_fbgn")), None)
        up = next((j for j, c in enumerate(low) if "uniprot" in c and "accession" in c), None)
        if None not in (sy, og, fb, up):
            hdr = (i, sy, og, fb, up); break
    if hdr is None:
        sys.exit("[ERROR] FlyBase table: header with gene_symbol/organism/primary_FBgn#/UniProt columns not found")
    i0, sy, og, fb, up = hdr
    acc2fb, sym2fb = collections.defaultdict(set), collections.defaultdict(set)
    for line in lines[i0 + 1:]:
        if line.startswith("#") or not line.strip():
            continue
        c = line.rstrip("\n").split("\t")
        if len(c) <= max(sy, og, fb, up) or c[og] != organism or not c[fb].startswith("FBgn"):
            continue
        sym2fb[c[sy]].add(c[fb])
        for a in re.split(r"[,;\s]+", c[up]):
            if a in wanted:
                acc2fb[a].add(c[fb])
    return acc2fb, sym2fb


def split_blocks(text):
    idx = text.find("\nMOTIF ")
    if idx == -1:
        raise ValueError("no MOTIF block in the MEME file")
    header, body = text[: idx + 1], text[idx + 1:]
    blocks, cur = [], []
    for line in body.splitlines(keepends=True):
        if line.startswith("MOTIF "):
            if cur: blocks.append("".join(cur))
            cur = [line]
        else:
            cur.append(line)
    if cur: blocks.append("".join(cur))
    return header, blocks


def validate_like_motifdiff(path):
    data = open(path).read()
    names = re.findall(r"MOTIF (.*)\n", data)
    bad = []
    if not re.compile(r'MEME version ([\d+\.*]+)').match(data): bad.append("no 'MEME version' at the start")
    if not re.findall(r"Background letter frequencies.*\n(A .* C .* G .* T .*)\n", data): bad.append("no background line")
    if not re.findall(r"strands: (.*)\n", data): bad.append("no strands line")
    if not re.findall(r"ALPHABET=(.*)\n", data): bad.append("no ALPHABET line")
    lp = re.findall(r"letter-probability.*\n((?:[ \t]*\d*\.?\d+[eE]?-?\d*[ \t]+\d*\.?\d+[eE]?-?\d*[ \t]+"
                    r"\d*\.?\d+[eE]?-?\d*[ \t]+\d*\.?\d+[eE]?-?\d*[ \t]*\n)+)", data)
    if len(lp) != len(names): bad.append(f"{len(names)} MOTIF lines but {len(lp)} readable matrices")
    if bad:
        print("[ERROR] the MEME file would fail in MotifDiff:", *bad, sep="\n   - ", file=sys.stderr); sys.exit(2)
    print(f"[ok] MotifDiff validation: {len(names)} motifs, {len(lp)} matrices", file=sys.stderr)
    return names


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--transfac", required=True)
    ap.add_argument("--meme", required=True)
    ap.add_argument("--idmapping", required=True, help="DROME_7227_idmapping.dat.gz")
    ap.add_argument("--flybase-table", required=True, help="fbgn_NAseq_Uniprot_fb_*.tsv.gz")
    ap.add_argument("--out", default="dmel_jaspar.meme")
    ap.add_argument("--map-out", default="dmel_motif_map.tsv")
    ap.add_argument("--status-out", default="dmel_motif_status.tsv")
    ap.add_argument("--accept", default="agree,acc_only,symbol_sibling")
    ap.add_argument("--overrides", default=None,
                    help="TSV: matrix_id, fbgns (';'-separated), note; status becomes 'curated'")
    ap.add_argument("--organism", default="Dmel")
    a = ap.parse_args()
    if not a.out.endswith(".meme"):
        sys.exit("[ERROR] --out must end in '.meme' (getDiff reads the format by extension)")
    accept = {s.strip() for s in a.accept.split(",") if s.strip()}
    bad = accept - {"agree", "acc_only", "symbol_sibling", "symbol_only"}
    if bad: sys.exit(f"[ERROR] --accept: {sorted(bad)} can never be accepted "
                     "(valid: agree, acc_only, symbol_sibling, symbol_only)")

    motifs = parse_transfac(a.transfac)
    wanted = {u for m in motifs for u in m["uniprot"]}
    print(f"[info] TRANSFAC: {len(motifs)} motifs, {len(wanted)} distinct accessions", file=sys.stderr)
    A, nA = load_idmapping(a.idmapping, wanted)
    if nA == 0:
        print("[warning] route A found no 'FlyBase' rows for these accessions; check the idmapping file", file=sys.stderr)
    B, sym2fb = load_flybase_table(a.flybase_table, wanted, a.organism)
    print(f"[info] route A: {len(A)} accessions with FBgn | route B: {len(B)} | Dmel current symbols: {len(sym2fb)}", file=sys.stderr)

    rows, counts = [], collections.Counter()
    for m in motifs:
        partners = [p for p in m["symbol"].split("::") if p]
        acc, acc_detail = set(), []
        for u in m["uniprot"]:
            ga, gb = A.get(u, set()), B.get(u, set())
            acc |= ga | gb
            note = f"{u}:A={','.join(sorted(ga)) or '-'}|B={','.join(sorted(gb)) or '-'}"
            if ga and gb and not (ga & gb): note += "|A!=B"
            acc_detail.append(note)
        sym, sym_detail = set(), []
        for p in partners:
            g = sym2fb.get(p, set()); sym |= g
            sym_detail.append(f"{p}={','.join(sorted(g)) or '-'}")
        if acc and sym:
            status = "agree" if (sym <= acc or acc <= sym) else "disagree"
        elif acc: status = "acc_only"
        elif sym: status = "symbol_only"
        else: status = "none"
        fbgns = (acc | sym) if status == "agree" else (acc if status == "acc_only" else (sym if status == "symbol_only" else set()))
        m.update(status=status, fbgns=sorted(fbgns), n_partners=max(1, len(partners)),
                 detail="; ".join(acc_detail + sym_detail), _sym=sym)
        rows.append(m)

    # sibling pass: symbol_only motifs backed by another version of the same matrix
    by_base = collections.defaultdict(list)
    for m in rows:
        by_base[m["matrix_id"].split(".")[0]].append(m)
    for m in rows:
        if m["status"] != "symbol_only":
            continue
        for o in by_base[m["matrix_id"].split(".")[0]]:
            if o is not m and o["status"] in ("agree", "acc_only") and m["_sym"] <= set(o["fbgns"]):
                m["status"] = "symbol_sibling"
                m["detail"] += f"; sibling {o['matrix_id']} ({o['status']})"
                break
    if a.overrides:
        dmel_fbgns = {g for gs in sym2fb.values() for g in gs}
        by_id = {m["matrix_id"]: m for m in rows}
        with open(a.overrides) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                mid = r["matrix_id"].strip()
                gs = sorted(g.strip() for g in r["fbgns"].split(";") if g.strip())
                if mid not in by_id:
                    print(f"[warning] override for {mid}: no such motif in the TRANSFAC file, ignored", file=sys.stderr)
                    continue
                unknown = [g for g in gs if g not in dmel_fbgns]
                if not gs or unknown:
                    sys.exit(f"[ERROR] override for {mid}: FBgn not found among the {a.organism} rows of the FlyBase table: {unknown or 'empty list'}")
                m = by_id[mid]
                m["detail"] += f"; override (was {m['status']}): {r.get('note', '').strip()}"
                m["status"], m["fbgns"] = "curated", gs
                print(f"[info] override applied: {mid} -> {';'.join(gs)}", file=sys.stderr)
    for m in rows:
        m["accepted"] = m["status"] in accept or m["status"] == "curated"
        counts[m["status"]] += 1
    print("[info] status counts:", dict(counts), file=sys.stderr)

    with open(a.status_out, "w") as f:
        f.write("matrix_id\tsymbol\tuniprot_ids\tstatus\taccepted\tfbgns\tdetail\n")
        for m in rows:
            f.write("\t".join([m["matrix_id"], m["symbol"], ";".join(m["uniprot"]), m["status"],
                               "yes" if m["accepted"] else "no", ";".join(m["fbgns"]), m["detail"]]) + "\n")
    review = [m for m in rows if not m["accepted"]]
    print(f"[info] not accepted: {len(review)} (see {a.status_out})", file=sys.stderr)
    for m in review[:15]:
        print(f"   {m['matrix_id']}\t{m['symbol']}\t{m['status']}\t{m['detail'][:110]}", file=sys.stderr)

    ok = {m["matrix_id"]: m for m in rows if m["accepted"]}
    header, blocks = split_blocks(open(a.meme).read())
    kept, out_rows, seen = [], [], set()
    for b in blocks:
        name = b.splitlines()[0][len("MOTIF "):].rstrip()
        mid = name.split()[0]
        if mid in ok:
            kept.append(b if b.endswith("\n") else b + "\n"); seen.add(mid)
            m = ok[mid]
            out_rows.append((name, mid, m["symbol"], ";".join(m["uniprot"]), ";".join(m["fbgns"]), str(m["n_partners"]), m["status"]))
    miss = set(ok) - seen
    if miss: print(f"[warning] {len(miss)} accepted motif(s) without a block in the MEME file: {sorted(miss)[:10]}", file=sys.stderr)
    with open(a.out, "w") as f:
        f.write(header); f.write("".join(kept))
    names = validate_like_motifdiff(a.out)
    if set(names) != {r[0] for r in out_rows}: sys.exit("[ERROR] MEME names differ from the map")
    with open(a.map_out, "w") as f:
        f.write("motif_name_in_diff_header\tmatrix_id\tsymbol\tuniprot_ids\tfbgns\tn_partners\tstatus\n")
        for r in out_rows: f.write("\t".join(r) + "\n")
    print(f"[ok] {len(out_rows)} motifs -> {a.out}, {a.map_out}", file=sys.stderr)


if __name__ == "__main__":
    main()
