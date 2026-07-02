from Bio import Entrez, SeqIO
import time

Entrez.email = "test@example.com"

# Exact Danio rerio mRNA RefSeq accessions
ACCESSIONS = {
    "MHC-I": "NM_131526.2",
    "MHC-II": "NM_131174.1",
    "TLR3": "NM_001013267.1",
    "TLR7": "NM_001128711.1",
    "RIG-I": "NM_001082806.1",
    "MDA5": "NM_001083861.1",
    "IL-1b": "NM_212844.2",
    "IL-10": "NM_001020785.1",
    "TNF-a": "NM_212859.2",
    "IFN-g": "NM_212864.1",
    "HSP70": "NM_131233.1",
    "HSP90": "NM_131328.2"
}

records = []
print("Fetching exact reference sequences...")

for gene, acc in ACCESSIONS.items():
    try:
        fetch_handle = Entrez.efetch(db="nucleotide", id=acc, rettype="fasta", retmode="text")
        seq_record = SeqIO.read(fetch_handle, "fasta")
        fetch_handle.close()
        seq_record.id = gene
        seq_record.description = f"Reference {gene} from Danio rerio ({acc})"
        records.append(seq_record)
        print(f"✅ Downloaded {gene} ({acc})")
        time.sleep(1)
    except Exception as e:
        print(f"❌ Error fetching {gene} ({acc}): {e}")

SeqIO.write(records, "data/ref_genes.fasta", "fasta")
print(f"\nSaved {len(records)} sequences to data/ref_genes.fasta")
