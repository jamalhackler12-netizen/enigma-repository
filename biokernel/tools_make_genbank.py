#!/usr/bin/env python3
"""Emit the hallmark CDS as GenBank flat file, for the Engine's genome.py.

genome.py parses FASTA *and* GenBank with provenance. FASTA carries provenance
only in a header line this project invented; GenBank carries it in structured
fields the format defines -- LOCUS, ACCESSION, VERSION, DBLINK, source and CDS
features with qualifiers. For a parser that records where a sequence came from,
GenBank is the better input, so the interlock should exercise both.

Reads only the committed assets, so the output is reproducible without network:
  enigma_engine/assets/hallmark_cds_grch38.fasta
  enigma_engine/assets/hallmark_gene_index.csv
"""

import csv
import os
import textwrap
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ASSETS = os.path.join(HERE, "enigma_engine", "assets")
FASTA = os.path.join(ASSETS, "hallmark_cds_grch38.fasta")
INDEX = os.path.join(ASSETS, "hallmark_gene_index.csv")
OUT = os.path.join(ASSETS, "hallmark_cds_grch38.gb")

MOLTYPE = "DNA"
DIVISION = "PRI"          # primate
TODAY = time.strftime("%d-%b-%Y", time.gmtime()).upper()


def locus_line(name, length, moltype=MOLTYPE, topology="linear",
               division=DIVISION, date=TODAY):
    """Build the LOCUS line by column position, not by padding.

    GenBank's LOCUS line is column-positional, and a parser reads fields at
    fixed offsets rather than by splitting on whitespace. Calibrated against the
    canonical example:

        LOCUS       AB000263                 368 bp    mRNA    linear   PRI 05-FEB-1999

    0-based offsets: name 12, length right-justified ending 39, "bp" 41,
    molecule type 47, topology 55, division 64, date 68.
    """
    row = [" "] * 80

    def put(at, text):
        for k, ch in enumerate(str(text)):
            row[at + k] = ch

    put(0, "LOCUS")
    put(12, str(name)[:16])
    n = str(int(length))
    put(40 - len(n), n)          # right-justified, last character at offset 39
    put(41, "bp")
    put(47, moltype)
    put(55, topology)
    put(64, division)
    put(68, date)
    return "".join(row).rstrip()


def read_fasta(path):
    seqs, name, chunks = {}, None, []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(chunks)
                name, chunks = line[1:].split("|")[0], []
            else:
                chunks.append(line)
    if name:
        seqs[name] = "".join(chunks)
    return seqs


def read_index(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return {r["symbol"]: r for r in csv.DictReader(fh)}


def wrap_qualifier(key, value, quote=True):
    body = f'/{key}="{value}"' if quote else f"/{key}={value}"
    return textwrap.wrap(body, width=58, initial_indent=" " * 21,
                         subsequent_indent=" " * 21, break_long_words=True)


def sequence_block(seq):
    out = []
    for start in range(0, len(seq), 60):
        row = seq[start:start + 60].lower()
        groups = " ".join(row[i:i + 10] for i in range(0, len(row), 10))
        out.append(f"{start + 1:>9} {groups}")
    return out


def record(symbol, seq, meta):
    n = len(seq)
    strand = "+" if str(meta["strand"]) == "1" else "-"
    lines = [
        locus_line(symbol, n),
        f"DEFINITION  Homo sapiens {symbol} coding sequence, canonical transcript",
        f"            {meta['transcript_id']}, from Ensembl {meta['assembly']}.",
        f"ACCESSION   {meta['gene_id']}",
        # VERSION must agree with ACCESSION; the transcript identifier is not an
        # accession.version pair, so it is carried in DBLINK and /db_xref instead.
        f"VERSION     {meta['gene_id']}",
        f"DBLINK      Ensembl:{meta['gene_id']}",
        f"            Ensembl:{meta['transcript_id']}",
        "KEYWORDS    aging hallmark; CDS; canonical transcript.",
        "SOURCE      Homo sapiens (human)",
        "  ORGANISM  Homo sapiens",
        "            Eukaryota; Metazoa; Chordata; Craniata; Vertebrata; Euteleostomi;",
        "            Mammalia; Eutheria; Euarchontoglires; Primates; Haplorrhini;",
        "            Catarrhini; Hominidae; Homo.",
        "COMMENT     Retrieved from Ensembl REST for the Enigma Engine BioKernel.",
        "            Simulation and research-planning use only. This record carries",
        "            sequence and provenance; it carries no protocol, reagent or dose.",
        "FEATURES             Location/Qualifiers",
        f"     source          1..{n}",
    ]
    lines += wrap_qualifier("organism", "Homo sapiens")
    lines += wrap_qualifier("db_xref", "taxon:9606")
    lines += wrap_qualifier("chromosome", meta["chrom"])
    lines += wrap_qualifier(
        "note",
        f"genomic locus chr{meta['chrom']}:{meta['start']}-{meta['end']} "
        f"strand {strand} on {meta['assembly']}")
    lines.append(f"     CDS             1..{n}")
    lines += wrap_qualifier("gene", symbol)
    lines += wrap_qualifier("locus_tag", meta["gene_id"])
    lines += wrap_qualifier("codon_start", "1", quote=False)
    lines += wrap_qualifier("transl_table", "1", quote=False)
    lines += wrap_qualifier("db_xref", f"Ensembl:{meta['transcript_id']}")
    lines += wrap_qualifier("note", f"GC fraction {meta['cds_gc']}")
    lines.append("ORIGIN")
    lines += sequence_block(seq)
    lines.append("//")
    return "\n".join(lines)


def main():
    seqs, index = read_fasta(FASTA), read_index(INDEX)
    missing = sorted(set(index) - set(seqs))
    if missing:
        raise SystemExit(f"index lists genes absent from the FASTA: {missing}")

    records = []
    for symbol in index:
        seq = seqs[symbol]
        if len(seq) != int(index[symbol]["cds_length"]):
            raise SystemExit(
                f"{symbol}: FASTA length {len(seq)} disagrees with index "
                f"{index[symbol]['cds_length']}")
        records.append(record(symbol, seq, index[symbol]))

    with open(OUT, "w", encoding="utf-8") as fh:
        fh.write("\n".join(records) + "\n")

    total = sum(len(seqs[s]) for s in index)
    print(f"wrote {OUT}")
    print(f"  records {len(records)}  bases {total:,}  bytes {os.path.getsize(OUT):,}")


if __name__ == "__main__":
    main()
