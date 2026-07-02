from Bio import Entrez, SeqIO
Entrez.email = "test@example.com"
handle = Entrez.esearch(db="nucleotide", term="Danio rerio[Organism] AND mhc2dab[Gene] AND mRNA[Filter]", retmax=1)
record = Entrez.read(handle)
handle.close()
if record["IdList"]:
    acc = record["IdList"][0]
    fetch_handle = Entrez.efetch(db="nucleotide", id=acc, rettype="fasta", retmode="text")
    seq_record = SeqIO.read(fetch_handle, "fasta")
    fetch_handle.close()
    seq_record.id = "MHC-II"
    with open("data/ref_genes.fasta", "a") as f:
        SeqIO.write(seq_record, f, "fasta")
    print("Appended MHC-II")
else:
    print("MHC-II not found")
