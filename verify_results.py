# verify_results.py - Ejecutar después del pipeline
import pandas as pd
import os

def verify_pipeline():
    issues = []
    
    # 1. Verificar PAML validation
    if os.path.exists("output/paml_validation_results.csv"):
        df = pd.read_csv("output/paml_validation_results.csv")
        valid = df[df['dNdS_PAML_codeml'] != "NA"]
        n_valid = len(valid)
        if n_valid < 30:
            issues.append(f"PAML: Esperadas al menos 30 exitosas, encontradas {n_valid}")
    
    # 2. Verificar especies endémicas
    if os.path.exists("endemic_fish_genomes.csv"):
        df = pd.read_csv("endemic_fish_genomes.csv")
        n_endemic = df['species'].nunique()
        if n_endemic != 4:
            issues.append(f"Endémicas: Esperadas 4, encontradas {n_endemic}")
    
    # 3. Verificar reporte principal
    if os.path.exists("output/reporte_analisis.md"):
        with open("output/reporte_analisis.md") as f:
            content = f.read()
            if "Score_Resiliencia_Inmune" not in content:
                issues.append("Reporte: No contiene Score_Resiliencia_Inmune")
    
    if issues:
        print("❌ PROBLEMAS ENCONTRADOS:")
        for i in issues:
            print(f"   - {i}")
    else:
        print("✅ Todas las verificaciones pasaron")
    
    return len(issues) == 0

if __name__ == "__main__":
    verify_pipeline()
