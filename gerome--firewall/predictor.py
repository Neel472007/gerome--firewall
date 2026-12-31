import json

def generate_susceptibility_report(analysis_result, infection_site="Systemic / General"):
    """
    Evaluates antimicrobial predictions using a 5-tier taxonomy:
    1. Expected Resistant (Intrinsic species rules)
    2. Not Applicable / Inappropriate (Spectrum or Anatomical contraindications)
    3. Predicted Resistant (Genomic marker match)
    4. Insufficient Genomic Data (Genome size < 100 kb)
    5. Indeterminate (Absence of marker DOES NOT prove susceptibility)
    """
    detected_genes = analysis_result.get("detected_genes", [])
    is_sufficient = analysis_result.get("is_sufficient", False)
    species = analysis_result.get("species", "Bacterial Isolate")

    panel = [
        {"Antibiotic": "Ampicillin", "Class": "Penicillins"},
        {"Antibiotic": "Ceftriaxone", "Class": "Cephalosporins"},
        {"Antibiotic": "Meropenem", "Class": "Carbapenems"},
        {"Antibiotic": "Ciprofloxacin", "Class": "Fluoroquinolones"},
        {"Antibiotic": "Amikacin", "Class": "Aminoglycosides"},
        {"Antibiotic": "Colistin", "Class": "Polymyxins"},
        {"Antibiotic": "Fosfomycin", "Class": "Epoxide"},
        {"Antibiotic": "Trimethoprim-Sulfamethoxazole", "Class": "Folate Inhibitor"},
        {"Antibiotic": "Daptomycin", "Class": "Lipopeptide"},
        {"Antibiotic": "Nitrofurantoin", "Class": "Nitrofuran"}
    ]

    report = []

    for item in panel:
        drug = item["Antibiotic"]
        drug_class = item["Class"]

        triggering_genes = []
        for g in detected_genes:
            targets = g.get("targets", [])
            if drug in targets or drug_class.lower() in g.get("drug_class", "").lower():
                triggering_genes.append(g)

        # Tier 1: Intrinsic / Expected Resistance Rules
        if "Klebsiella pneumoniae" in species and drug == "Ampicillin":
            prediction = "Expected Resistant"
            primary_det = "Intrinsic SHV Beta-Lactamase"
            confidence = "Established Phenotypic Rule (EUCAST/CLSI)"
            mechanism_expl = "K. pneumoniae possesses intrinsic chromosomal beta-lactamase activity conferring Ampicillin resistance."
            pkpd_note = "Ineffective; agent restricted by intrinsic resistance."

        # Tier 2: Organism Spectrum Restrictions
        elif drug == "Daptomycin" and any(g in species for g in ["Klebsiella", "Escherichia", "Pseudomonas", "Enterobacter"]):
            prediction = "Not Applicable / Inappropriate"
            primary_det = "Lack of Gram-Negative Activity"
            confidence = "High (Spectrum Mismatch)"
            mechanism_expl = "Daptomycin lacks clinically useful spectrum against Gram-negative bacterial pathogens."
            pkpd_note = "Inappropriate organism-drug combination."

        # Tier 3: Anatomical Site Contraindications
        elif drug == "Nitrofurantoin" and infection_site in ["Bloodstream / Sepsis", "Lower Respiratory (Pneumonia)", "Systemic / General"]:
            prediction = "Not Applicable / Inappropriate"
            primary_det = "Site-Specific Pharmacological Limit"
            confidence = "High (PK/PD Contraindication)"
            mechanism_expl = "Nitrofurantoin does not achieve therapeutic tissue/plasma levels for systemic or pulmonary infections."
            pkpd_note = "CONTRAINDICATED: Restricted exclusively to uncomplicated lower urinary tract infections."

        elif drug == "Daptomycin" and infection_site == "Lower Respiratory (Pneumonia)":
            prediction = "Not Applicable / Inappropriate"
            primary_det = "Surfactant Inactivation"
            confidence = "High (PK/PD Contraindication)"
            mechanism_expl = "Daptomycin is bound and functionally inactivated by pulmonary surfactant."
            pkpd_note = "CONTRAINDICATED in pulmonary infections."

        elif drug == "Fosfomycin" and infection_site in ["Bloodstream / Sepsis", "Lower Respiratory (Pneumonia)"]:
            prediction = "Not Applicable / Inappropriate"
            primary_det = "Formulation & Penetration Restriction"
            confidence = "High (PK/PD Limit)"
            mechanism_expl = "Oral Fosfomycin is restricted to lower UTI; systemic sepsis requires validated IV dosing protocols."
            pkpd_note = "UNSUITABLE: Oral formulations do not yield therapeutic systemic serum levels."

        # Tier 4: Acquired Genomic Resistance Marker Match
        elif len(triggering_genes) > 0:
            prediction = "Predicted Resistant"
            primary_det = ", ".join([g["name"] for g in triggering_genes])
            confidence = "High (Deterministic Sequence Match)"
            mechanisms = " | ".join([g["mechanism"] for g in triggering_genes])
            mechanism_expl = f"Resistance triggered by detected marker(s): {mechanisms}"
            pkpd_note = "Target marker detected; high probability of therapeutic failure."

        # Tier 5: Insufficient Data or Indeterminate Category (Absence != Susceptible)
        elif not is_sufficient:
            prediction = "Insufficient Genomic Data"
            primary_det = "Assembly Length < 100 kb"
            confidence = "Low (Fragment Assessment Only)"
            mechanism_expl = "Sequence fragment is too short to evaluate genome-wide resistance mechanisms."
            pkpd_note = "PK/PD Assessment Not Performed (Insufficient Sequence Data)."

        elif drug == "Colistin":
            prediction = "Indeterminate"
            primary_det = "CLSI Breakpoint Rule"
            confidence = "Requires Laboratory AST / MIC"
            mechanism_expl = "CLSI standards define no 'Susceptible' category for Colistin (Intermediate/Resistant only)."
            pkpd_note = "Laboratory MIC testing required before clinical consideration."

        else:
            prediction = "Indeterminate"
            primary_det = "None Detected in Target Panel"
            confidence = "Unconfirmed (Absence != Susceptibility)"
            mechanism_expl = "No primary resistance markers detected in target database. Laboratory AST is required."
            pkpd_note = "PK/PD Assessment Not Performed (Requires Experimental MIC & Dosing Data)."

        # Rescue Alternatives Engine
        alternatives = []
        if "Resistant" in prediction:
            all_detected_names = [g["name"] for g in detected_genes]
            if "mcr-1" not in all_detected_names and drug != "Colistin":
                alternatives.append({
                    "drug": "Colistin",
                    "class": "Polymyxin",
                    "mechanism": "No mcr-1 detected. Requires MIC testing prior to administration."
                })
            if "armA" not in all_detected_names and drug != "Amikacin":
                alternatives.append({
                    "drug": "Amikacin",
                    "class": "Aminoglycoside",
                    "mechanism": "No armA 16S rRNA methyltransferase detected. Subject to laboratory AST."
                })

        report.append({
            "Antibiotic": drug,
            "Class": drug_class,
            "Prediction": prediction,
            "Confidence": confidence,
            "Primary Determinant": primary_det,
            "Mechanism Explanation": mechanism_expl,
            "PKPD_Notes": pkpd_note,
            "Alternatives": alternatives,
            "Alternatives_JSON": json.dumps(alternatives)
        })

    return report