"""Small Biopython utilities for everyday sequence checks."""
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqUtils import gc_fraction

def read_fasta(path):
    return list(SeqIO.parse(path, "fasta"))

def gc_percent(sequence):
    return round(100 * gc_fraction(Seq(str(sequence))), 2)

def transcribe(sequence):
    return str(Seq(str(sequence)).transcribe())

def translate(sequence):
    return str(Seq(str(sequence)).translate(to_stop=False))

def first_stop_codon(sequence):
    seq = str(sequence).upper()
    for index in range(0, len(seq) - 2, 3):
        if seq[index:index + 3] in {"TAA", "TAG", "TGA"}:
            return index // 3 + 1
    return None

def summarise_record(record):
    seq = str(record.seq).upper()
    return {
        "id": record.id,
        "length": len(seq),
        "gc_percent": gc_percent(seq),
        "start_codon": seq[:3],
        "stop_codon": seq[-3:],
        "first_stop_codon": first_stop_codon(seq),
    }

if __name__ == "__main__":
    import sys, json
    for record in read_fasta(sys.argv[1]):
        print(json.dumps(summarise_record(record), indent=2))
