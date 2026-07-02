# =============================================================================
# CALCULATE_EMPIRICAL_EVOLUTION.PY
# FUENTE DE DATOS: Alineamientos de genes locales extraídos (BLAST) y 
# secuencias promotoras extraídas de genomas empíricos (NCBI).
# PROPÓSITO: Cálculo de métricas evolutivas y estructurales 100% empíricas:
# dN/dS (Nei-Gojobori 1986), diversidad nucleotídica (Pi) e Índice de
# Inducibilidad Térmica (conteos de elementos de estrés térmico - HSE).
# Adicionalmente, genera archivos PHY/CTL listos para PAML codeml (Yang 2007).
# =============================================================================
import os
import glob
import subprocess
import pandas as pd
import numpy as np
import math
from pathlib import Path

BLASTN = "./ncbi-blast-2.16.0+/bin/blastn"
BLASTDBCMD = "./ncbi-blast-2.16.0+/bin/blastdbcmd"
GENOMES_DIR = "data/genomes/"
BLAST_TSV_DIR = "data/"
OUTPUT_CSV = "data/empirical_evolution_metrics.csv"
GENES_LIST = ["MHC-I", "MHC-II", "TLR3", "TLR7", "RIG-I", "MDA5", "IL-1b", "IL-10", "TNF-a", "IFN-g", "HSP70", "HSP90"]

# Standard Genetic Code
GENETIC_CODE = {
    'ATA':'I', 'ATC':'I', 'ATT':'I', 'ATG':'M',
    'ACA':'T', 'ACC':'T', 'ACG':'T', 'ACT':'T',
    'AAC':'N', 'AAT':'N', 'AAA':'K', 'AAG':'K',
    'AGC':'S', 'AGT':'S', 'AGA':'R', 'AGG':'R',
    'CTA':'L', 'CTC':'L', 'CTG':'L', 'CTT':'L',
    'CCA':'P', 'CCC':'P', 'CCG':'P', 'CCT':'P',
    'CAC':'H', 'CAT':'H', 'CAA':'Q', 'CAG':'Q',
    'CGA':'R', 'CGC':'R', 'CGG':'R', 'CGT':'R',
    'GTA':'V', 'GTC':'V', 'GTG':'V', 'GTT':'V',
    'GCA':'A', 'GCC':'A', 'GCG':'A', 'GCT':'A',
    'GAC':'D', 'GAT':'D', 'GAA':'E', 'GAG':'E',
    'GGA':'G', 'GGC':'G', 'GGG':'G', 'GGT':'G',
    'TCA':'S', 'TCC':'S', 'TCG':'S', 'TCT':'S',
    'TTC':'F', 'TTT':'F', 'TTA':'L', 'TTG':'L',
    'TAC':'Y', 'TAT':'Y', 'TAA':'_', 'TAG':'_', 'TGA':'_'
}

def get_syn_nonsyn_sites(codon):
    """Estimate proportion of synonymous and nonsynonymous sites in a codon (simplified NG86)."""
    if codon not in GENETIC_CODE or GENETIC_CODE[codon] == '_':
        return 0, 0
    
    syn = 0
    bases = ['A', 'C', 'G', 'T']
    for i in range(3):
        for b in bases:
            if b == codon[i]: continue
            mut_codon = codon[:i] + b + codon[i+1:]
            if mut_codon in GENETIC_CODE and GENETIC_CODE[mut_codon] == GENETIC_CODE[codon]:
                syn += 1.0 / 3.0
    return syn, 3.0 - syn

def get_pathway_averages(codon1, codon2, GENETIC_CODE):
    """Calcula Sd y Nd promediando todos los caminos posibles entre dos codones."""
    diffs = [i for i, (a, b) in enumerate(zip(codon1, codon2)) if a != b]
    muts = len(diffs)
    
    if muts == 1:
        return (1, 0) if GENETIC_CODE[codon1] == GENETIC_CODE[codon2] else (0, 1)
        
    if muts == 2:
        sd_total, nd_total, valid_paths = 0, 0, 0
        for first_mut in diffs:
            c_int = list(codon1)
            c_int[first_mut] = codon2[first_mut]
            c_int_str = "".join(c_int)
            if GENETIC_CODE.get(c_int_str, '_') != '_':
                valid_paths += 1
                sd1 = 1 if GENETIC_CODE[codon1] == GENETIC_CODE[c_int_str] else 0
                sd2 = 1 if GENETIC_CODE[c_int_str] == GENETIC_CODE[codon2] else 0
                sd_total += (sd1 + sd2)
                nd_total += (2 - sd1 - sd2)
        return (sd_total / valid_paths, nd_total / valid_paths) if valid_paths > 0 else (0, 0)
        
    if muts == 3:
        import itertools
        sd_total, nd_total, valid_paths = 0, 0, 0
        for p in itertools.permutations([0, 1, 2]):
            c = list(codon1)
            valid = True
            path_sd, path_nd = 0, 0
            curr_aa = GENETIC_CODE[codon1]
            for step in p:
                c[step] = codon2[step]
                c_str = "".join(c)
                if GENETIC_CODE.get(c_str, '_') == '_':
                    valid = False; break
                next_aa = GENETIC_CODE[c_str]
                if curr_aa == next_aa: path_sd += 1
                else: path_nd += 1
                curr_aa = next_aa
            if valid:
                valid_paths += 1
                sd_total += path_sd
                nd_total += path_nd
        return (sd_total / valid_paths, nd_total / valid_paths) if valid_paths > 0 else (0, 0)
    return (0, 0)

def calculate_ng86(seq1, seq2):
    """
    Calculates Ka/Ks using the Nei-Gojobori (1986) method for two aligned sequences.
    CITA (CITATION): Nei, M., & Gojobori, T. (1986). Simple methods for estimating 
    the numbers of synonymous and nonsynonymous nucleotide substitutions. 
    Molecular Biology and Evolution, 3(5), 418-426.
    """
    S = 0.0
    N = 0.0
    Sd = 0.0
    Nd = 0.0
    
    for i in range(0, len(seq1) - 2, 3):
        codon1 = seq1[i:i+3].upper()
        codon2 = seq2[i:i+3].upper()
        
        if '-' in codon1 or '-' in codon2 or 'N' in codon1 or 'N' in codon2:
            continue
        if codon1 not in GENETIC_CODE or codon2 not in GENETIC_CODE:
            continue
        if GENETIC_CODE[codon1] == '_' or GENETIC_CODE[codon2] == '_':
            continue
            
        s1, n1 = get_syn_nonsyn_sites(codon1)
        s2, n2 = get_syn_nonsyn_sites(codon2)
        S += (s1 + s2) / 2.0
        N += (n1 + n2) / 2.0
        
        if codon1 != codon2:
            sd_add, nd_add = get_pathway_averages(codon1, codon2, GENETIC_CODE)
            Sd += sd_add
            Nd += nd_add
                    
    if S == 0 or N == 0:
        return np.nan
        
    pS = Sd / S
    pN = Nd / N
    
    # Jukes-Cantor correction
    try:
        if pS < 0.75:
            dS = -0.75 * math.log(1 - (4.0/3.0)*pS)
        else:
            dS = np.nan
            
        if pN < 0.75:
            dN = -0.75 * math.log(1 - (4.0/3.0)*pN)
        else:
            dN = np.nan
            
        if np.isnan(dS) or np.isnan(dN) or dS == 0:
            return np.nan
            
        return dN / dS
    except ValueError:
        return np.nan

def calculate_pi(seq1, seq2):
    """
    Calculates nucleotide diversity (pi) between two aligned sequences.
    METODOLOGÍA: Cálculo directo de la p-distancia (proporción de diferencias)
    sobre el alineamiento de pares homólogos, excluyendo gaps e indeterminaciones.
    """
    diffs = 0
    valid = 0
    for a, b in zip(seq1, seq2):
        if a != '-' and b != '-' and a != 'N' and b != 'N':
            valid += 1
            if a != b:
                diffs += 1
    if valid == 0: return np.nan
    return diffs / valid

def count_hse(seq):
    """Counts Heat Shock Elements (HSE) in a promoter sequence. Canonical HSE is nGAAn."""
    seq = seq.upper()
    hse_fwd = seq.count('GAA')
    hse_rev = seq.count('TTC')
    return hse_fwd + hse_rev

def main():
    print("======================================================")
    print(" COMPUTING EMPIRICAL EVOLUTIONARY METRICS (PURE PYTHON)")
    print("======================================================")
    
    # Re-run BLAST with qseq and sseq to get the alignments for NG86 and Pi
    # We will do this by parsing the existing TSVs and just running a targeted blastn or doing it globally
    
    print("1. Extracting aligned sequences for Ka/Ks and Pi, and promoters for HSE...")
    print("   -> ALSO generating strict PAML (codeml) .phy alignments and .ctl control files for Q1 validation...")
    
    paml_dir = Path("data/paml_validation")
    paml_dir.mkdir(parents=True, exist_ok=True)
    
    fasta_files = glob.glob(f"{GENOMES_DIR}**/*.fna", recursive=True)
    
    results = []
    
    for fna in fasta_files:
        genome_path = Path(fna)
        accession = genome_path.parent.name
        db_path = str(genome_path.with_suffix(''))
        blast_out = f"data/blast_{accession}.tsv"
        
        if not os.path.exists(blast_out):
            continue
            
        print(f"Procesando: {accession}")
        
        # We need qseq and sseq. The easiest way is to re-run blastn for this genome, 
        # but outputting qseq and sseq.
        blast_seq_out = f"data/blast_seq_{accession}.tsv"
        if not os.path.exists(blast_seq_out):
            cmd = [
                BLASTN, "-query", "data/ref_genes.fasta", "-db", db_path,
                "-outfmt", "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qseq sseq",
                "-out", blast_seq_out, "-evalue", "1e-5", "-max_target_seqs", "1"
            ]
            subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            
        row_data = {"accession": accession}
        for g in GENES_LIST:
            row_data[f"KaKs_{g}"] = np.nan
            row_data[f"Pi_{g}"] = np.nan
            row_data[f"HSE_{g}"] = 0
            
        if os.path.exists(blast_seq_out):
            try:
                df = pd.read_csv(blast_seq_out, sep='\t', header=None,
                               names=["qseqid", "sseqid", "pident", "length", "mismatch", "gapopen", 
                                      "qstart", "qend", "sstart", "send", "evalue", "bitscore", "qseq", "sseq"])
                                      
                for _, row in df.iterrows():
                    gene = str(row['qseqid']).strip()
                    if gene not in GENES_LIST: continue
                    
                    qseq = str(row['qseq']).strip()
                    sseq = str(row['sseq']).strip()
                    
                    # 1. dN/dS (Ka/Ks)
                    kaks = calculate_ng86(qseq, sseq)
                    if not np.isnan(kaks) and (np.isnan(row_data[f"KaKs_{gene}"]) or kaks > row_data[f"KaKs_{gene}"]):
                        row_data[f"KaKs_{gene}"] = kaks
                        
                    # 2. Pi
                    pi_val = calculate_pi(qseq, sseq)
                    if not np.isnan(pi_val):
                        row_data[f"Pi_{gene}"] = pi_val
                        
                    # 2.5 Generate PAML codeml files for Q1 validation
                    # Create a PHYLIP alignment for the two sequences
                    phy_content = f" 2 {len(qseq)}\n"
                    phy_content += f"Ref_Tilapia  {qseq}\n"
                    # truncate accession to 10 chars for strict phylip
                    short_acc = accession[:10].ljust(12)
                    phy_content += f"{short_acc} {sseq}\n"
                    
                    phy_file = paml_dir / f"{accession}_{gene}.phy"
                    ctl_file = paml_dir / f"{accession}_{gene}.ctl"
                    mlc_file = paml_dir / f"{accession}_{gene}.mlc"
                    
                    with open(phy_file, "w") as pf:
                        pf.write(phy_content)
                        
                    # Create PAML control file
                    ctl_content = f'''seqfile = {phy_file.name}
outfile = {mlc_file.name}
treefile = dummy.trees
noisy = 0
verbose = 0
runmode = -2    * pairwise comparison
seqtype = 1     * codons
CodonFreq = 2   * F3X4
model = 0       * one omega ratio
NSsites = 0     * one omega
icode = 0       * universal code
fix_kappa = 0   * estimate kappa
kappa = 2       * initial kappa
fix_omega = 0   * estimate omega
omega = 0.4     * initial omega
'''
                    with open(ctl_file, "w") as cf:
                        cf.write(ctl_content)
                        
                    # 3. HSE in promoter
                    # Extract 1000bp upstream
                    sseqid = str(row['sseqid']).strip()
                    sstart = int(row['sstart'])
                    send = int(row['send'])
                    
                    if sstart < send: # Plus strand
                        prom_start = max(1, sstart - 1000)
                        prom_end = sstart - 1
                        strand = "plus"
                    else:
                        prom_start = sstart + 1
                        prom_end = sstart + 1000
                        strand = "minus"
                        
                    if prom_end >= prom_start:
                        cmd_ext = [BLASTDBCMD, "-db", db_path, "-entry", sseqid, 
                                   "-range", f"{prom_start}-{prom_end}", "-strand", strand, "-outfmt", "%s"]
                        ext_res = subprocess.run(cmd_ext, capture_output=True, text=True)
                        if ext_res.returncode == 0:
                            prom_seq = ext_res.stdout.strip()
                            hse_count = count_hse(prom_seq)
                            if hse_count > row_data[f"HSE_{gene}"]:
                                row_data[f"HSE_{gene}"] = hse_count
                        else:
                            pass
                            
            except Exception as e:
                print(f"Error parsing {blast_seq_out}: {e}")
                
        results.append(row_data)
        
    df_results = pd.DataFrame(results)
    df_results.to_csv(OUTPUT_CSV, index=False)
    print(f"\n✅ All empirical metrics computed and saved to {OUTPUT_CSV}")

if __name__ == "__main__":
    main()
