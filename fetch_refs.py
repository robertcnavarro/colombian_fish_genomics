# =============================================================================
# FETCH_REFS.PY
# FUENTE DE DATOS: NCBI Nucleotide Database (vía Entrez API)
# PROPÓSITO: Descarga secuencias empíricas de ARNm (RefSeq) para genes
# inmunológicos diana usando Danio rerio como organismo modelo.
# =============================================================================
import os
from Bio import Entrez, SeqIO
import time

Entrez.email = "researcher@example.com"

TARGET_GENES = {
    "MHC-I": "Major histocompatibility complex class I",
    "MHC-II": "Major histocompatibility complex class II",
    "TLR3": "Toll-like receptor 3",
    "TLR7": "Toll-like receptor 7",
    "RIG-I": "RIG-I",
    "MDA5": "MDA5",
    "IL-1b": "Interleukin 1 beta",
    "IL-10": "Interleukin 10",
    "TNF-a": "Tumor necrosis factor alpha",
    "IFN-g": "Interferon gamma",
    "HSP70": "Heat shock protein 70",
    "HSP90": "Heat shock protein 90"
}

# Ref: Danio rerio or Oreochromis niloticus
organism = "Danio rerio"
records = []

print(f"Fetching reference sequences from NCBI for {organism}...")

for gene_symbol in TARGET_GENES:
    query = f"{organism}[Organism] AND {gene_symbol}[Gene] AND mRNA[Filter] AND RefSeq[Filter]"
    try:
        handle = Entrez.esearch(db="nucleotide", term=query, retmax=1)
        record = Entrez.read(handle)
        handle.close()
        
        if record["IdList"]:
            seq_id = record["IdList"][0]
            fetch_handle = Entrez.efetch(db="nucleotide", id=seq_id, rettype="fasta", retmode="text")
            seq_record = SeqIO.read(fetch_handle, "fasta")
            fetch_handle.close()
            
            # Change ID to just the gene symbol for easy parsing later
            seq_record.id = gene_symbol
            seq_record.description = f"Reference {gene_symbol} from {organism}"
            records.append(seq_record)
            print(f"✅ Downloaded {gene_symbol} ({seq_id})")
        else:
            print(f"❌ Could not find {gene_symbol}")
            # fallback query without RefSeq
            query2 = f"{organism}[Organism] AND {gene_symbol}[Gene] AND mRNA[Filter]"
            handle = Entrez.esearch(db="nucleotide", term=query2, retmax=1)
            record = Entrez.read(handle)
            handle.close()
            if record["IdList"]:
                seq_id = record["IdList"][0]
                fetch_handle = Entrez.efetch(db="nucleotide", id=seq_id, rettype="fasta", retmode="text")
                seq_record = SeqIO.read(fetch_handle, "fasta")
                fetch_handle.close()
                seq_record.id = gene_symbol
                seq_record.description = f"Reference {gene_symbol} from {organism}"
                records.append(seq_record)
                print(f"✅ Downloaded {gene_symbol} ({seq_id}) (fallback)")
            else:
                print(f"❌ Fallback also failed for {gene_symbol}")
                
        time.sleep(1) # Be nice to NCBI
    except Exception as e:
        print(f"Error fetching {gene_symbol}: {e}")

SeqIO.write(records, "data/ref_genes.fasta", "fasta")
print(f"\nSaved {len(records)} reference sequences to data/ref_genes.fasta")
