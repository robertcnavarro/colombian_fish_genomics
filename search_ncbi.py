from Bio import Entrez
Entrez.email = "[EMAIL_ADDRESS]"
queries = [
    "Danio rerio[Organism] AND (MHC-I OR mhc1zba OR \"major histocompatibility complex class I\") AND mRNA[Filter] AND RefSeq[Filter]",
    "Danio rerio[Organism] AND (MHC-II OR mhc2dab OR \"major histocompatibility complex class II\") AND mRNA[Filter] AND RefSeq[Filter]",
    "Danio rerio[Organism] AND (IL-1b OR il1b OR \"interleukin 1 beta\") AND mRNA[Filter] AND RefSeq[Filter]",
    "Danio rerio[Organism] AND (IL-10 OR il10 OR \"interleukin 10\") AND mRNA[Filter] AND RefSeq[Filter]",
    "Danio rerio[Organism] AND (TNF-a OR tnfa OR tnfb OR \"tumor necrosis factor\") AND mRNA[Filter] AND RefSeq[Filter]",
    "Danio rerio[Organism] AND (IFN-g OR ifng1 OR \"interferon gamma\") AND mRNA[Filter] AND RefSeq[Filter]",
    "Danio rerio[Organism] AND (MDA5 OR ifih1 OR \"melanoma differentiation-associated\") AND mRNA[Filter] AND RefSeq[Filter]"
]
for q in queries:
    handle = Entrez.esearch(db="nucleotide", term=q, retmax=1)
    record = Entrez.read(handle)
    handle.close()
    print(q.split("AND")[1].strip(), "->", record["IdList"])
