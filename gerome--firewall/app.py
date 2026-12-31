import streamlit as st
import pandas as pd
import plotly.graph_objects as go
from engine import GenomeFirewall
from predictor import generate_susceptibility_report
from pdf_generator import generate_clinical_pdf

# Page Setup
st.set_page_config(
    page_title="Genome Firewall — Clinical Decision Engine",
    layout="wide",
    initial_sidebar_state="collapsed"
)

# Minimalist Pitch Black Custom CSS
st.markdown("""
<style>
@import url('https://fonts.googleapis.com/css2?family=JetBrains+Mono:wght@400;500;700&family=Inter:wght@300;400;600;700&display=swap');

.stApp {
    background-color: #000000;
    color: #E5E7EB;
    font-family: 'Inter', -apple-system, sans-serif;
}

code, pre, .stDataFrame {
    font-family: 'JetBrains Mono', monospace !important;
}

.stDataFrame table { white-space: normal !important; }
.stDataFrame td { word-wrap: break-word !important; }

.card-metric {
    background: #0A0A0A;
    border: 1px solid #1F2937;
    border-radius: 4px;
    padding: 14px 18px;
}

.metric-hdr {
    color: #9CA3AF;
    font-size: 11px;
    text-transform: uppercase;
    letter-spacing: 1px;
    font-weight: 600;
    font-family: 'JetBrains Mono', monospace;
}

.metric-num {
    font-size: 24px;
    font-weight: 700;
    font-family: 'JetBrains Mono', monospace;
    margin-top: 4px;
}

.guide-box {
    background: #080808;
    border: 1px solid #1E293B;
    border-radius: 4px;
    padding: 12px 16px;
    margin-bottom: 20px;
    font-size: 12px;
    color: #94A3B8;
    line-height: 1.6;
}

.alert-box-warning {
    background: #180505;
    border: 1px solid #991B1B;
    border-radius: 4px;
    padding: 12px 16px;
    margin-bottom: 16px;
    color: #F87171;
    font-size: 12px;
    font-family: 'JetBrains Mono', monospace;
}

.dna-stage {
    display: flex;
    justify-content: center;
    align-items: center;
    background: #000000;
    padding: 30px;
    border-radius: 8px;
    border: 1px solid #1A1A1A;
    gap: 50px;
    margin: 10px 0 20px 0;
    overflow: hidden;
}

.dna-viewport {
    perspective: 1000px;
    width: 180px;
    height: 360px;
}

.dna-helix {
    position: relative;
    width: 100%;
    height: 100%;
    transform-style: preserve-3d;
    animation: spinHelix 12s linear infinite;
}

@keyframes spinHelix {
    0% { transform: rotateY(0deg) rotateX(10deg); }
    100% { transform: rotateY(360deg) rotateX(10deg); }
}

.dna-rung {
    position: absolute;
    width: 140px;
    height: 8px;
    left: 20px;
    transform-style: preserve-3d;
    cursor: pointer;
}

.rung-at { background: linear-gradient(90deg, #DFD18D 50%, #2C7B47 50%); border-radius: 4px; }
.rung-at:hover::after {
    content: "Base Pair: Adenine-Thymine";
    position: absolute;
    top: -24px;
    left: 50%;
    transform: translateX(-50%);
    background: #0A0A0A;
    border: 1px solid #DFD18D;
    color: #DFD18D;
    padding: 2px 6px;
    font-size: 10px;
    font-family: 'JetBrains Mono', monospace;
    white-space: nowrap;
    border-radius: 2px;
    z-index: 100;
}

.rung-gc { background: linear-gradient(90deg, #DE6576 50%, #E18E29 50%); border-radius: 4px; }
.rung-gc:hover::after {
    content: "Base Pair: Guanine-Cytosine";
    position: absolute;
    top: -24px;
    left: 50%;
    transform: translateX(-50%);
    background: #0A0A0A;
    border: 1px solid #DE6576;
    color: #DE6576;
    padding: 2px 6px;
    font-size: 10px;
    font-family: 'JetBrains Mono', monospace;
    white-space: nowrap;
    border-radius: 2px;
    z-index: 100;
}

.bb-left, .bb-right {
    position: absolute;
    width: 18px;
    height: 20px;
    background: #A5C9EB;
    border: 1px solid #7FA6CE;
    border-radius: 2px;
    box-shadow: 0 0 6px rgba(165, 201, 235, 0.4);
    cursor: pointer;
}
.bb-left { left: -9px; top: -6px; }
.bb-right { right: -9px; top: -6px; }

.r1  { top: 10px;   transform: rotateY(0deg); }
.r2  { top: 38px;  transform: rotateY(36deg); }
.r3  { top: 66px;  transform: rotateY(72deg); }
.r4  { top: 94px;  transform: rotateY(108deg); }
.r5  { top: 122px; transform: rotateY(144deg); }
.r6  { top: 150px; transform: rotateY(180deg); }
.r7  { top: 178px; transform: rotateY(216deg); }
.r8  { top: 206px; transform: rotateY(252deg); }
.r9  { top: 234px; transform: rotateY(288deg); }
.r10 { top: 262px; transform: rotateY(324deg); }
.r11 { top: 290px; transform: rotateY(360deg); }
.r12 { top: 318px; transform: rotateY(396deg); }

.annotations {
    display: flex;
    flex-direction: column;
    gap: 16px;
    font-family: 'JetBrains Mono', monospace;
}

.label-block {
    border-left: 2px solid #334155;
    padding-left: 12px;
}

.lbl-title {
    color: #64748B;
    font-size: 10px;
    text-transform: uppercase;
    letter-spacing: 1.5px;
    margin-bottom: 4px;
    font-weight: 600;
}

.lbl-item {
    font-size: 12px;
    color: #E2E8F0;
    display: flex;
    align-items: center;
    gap: 10px;
}

.color-chip {
    width: 14px;
    height: 14px;
    border-radius: 2px;
}
</style>
""", unsafe_allow_html=True)

# Header
hdr_left, hdr_right = st.columns([3, 1])
with hdr_left:
    st.markdown("<h3 style='margin:0; padding:0; font-weight:700; letter-spacing:1px; font-family:monospace;'>GENOME FIREWALL</h3>", unsafe_allow_html=True)
    st.markdown("<p style='color:#6B7280; font-size:12px; font-family:monospace; margin:0;'>RESEARCH ANTIMICROBIAL RESISTANCE INFERENCE PLATFORM</p>", unsafe_allow_html=True)

with hdr_right:
    st.markdown("<div style='text-align:right; font-family:monospace; color:#10B981; font-size:11px; padding-top:6px;'>[RESEARCH MODE]</div>", unsafe_allow_html=True)

st.divider()

# Instructions
st.markdown("""
<div class="guide-box">
<strong style="color: #E2E8F0;">QUICK START GUIDE:</strong><br>
<strong>Step 1:</strong> Select the anatomical infection site to apply physiological drug contraindications.<br>
<strong>Step 2:</strong> Upload a genomic FASTA file (.fasta, .fa, .fna) to trigger automated sequence quality evaluation and marker alignment.<br>
<strong>Step 3:</strong> Review the 5-tier susceptibility assessment, locus coordinates, and downloadable PDF research reports.
</div>
""", unsafe_allow_html=True)

# Controls
col_up, col_site = st.columns([2, 1])

with col_up:
    uploaded_file = st.file_uploader(
        "Upload Bacterial Genome FASTA File", 
        type=["fasta", "fa", "fna"],
        help="Select a genome assembly file containing bacterial DNA sequences."
    )

with col_site:
    infection_site = st.selectbox(
        "Anatomical Infection Site",
        ["Systemic / General", "Urinary Tract (UTI)", "Lower Respiratory (Pneumonia)", "Bloodstream / Sepsis"],
        help="Applies site-specific pharmacodynamics and tissue penetration rules."
    )

if not uploaded_file:
    # Unindented HTML Landing Stage
    dna_landing_html = """
<div class="dna-stage">
<div class="dna-viewport">
<div class="dna-helix">
<div class="dna-rung rung-at r1"><div class="bb-left"></div><div class="bb-right"></div></div>
<div class="dna-rung rung-gc r2"><div class="bb-left"></div><div class="bb-right"></div></div>
<div class="dna-rung rung-at r3"><div class="bb-left"></div><div class="bb-right"></div></div>
<div class="dna-rung rung-gc r4"><div class="bb-left"></div><div class="bb-right"></div></div>
<div class="dna-rung rung-at r5"><div class="bb-left"></div><div class="bb-right"></div></div>
<div class="dna-rung rung-gc r6"><div class="bb-left"></div><div class="bb-right"></div></div>
<div class="dna-rung rung-at r7"><div class="bb-left"></div><div class="bb-right"></div></div>
<div class="dna-rung rung-gc r8"><div class="bb-left"></div><div class="bb-right"></div></div>
<div class="dna-rung rung-at r9"><div class="bb-left"></div><div class="bb-right"></div></div>
<div class="dna-rung rung-gc r10"><div class="bb-left"></div><div class="bb-right"></div></div>
<div class="dna-rung rung-at r11"><div class="bb-left"></div><div class="bb-right"></div></div>
<div class="dna-rung rung-gc r12"><div class="bb-left"></div><div class="bb-right"></div></div>
</div>
</div>
<div class="annotations">
<div class="label-block">
<div class="lbl-title">Sugar-Phosphate Backbone (Outer Blue Ribbons)</div>
<div class="lbl-item">
<span class="color-chip" style="background:#A5C9EB; border: 1px solid #7FA6CE;"></span>
Sense Strand (5' &rarr; 3') [Left Ribbon]
</div>
<div class="lbl-item" style="margin-top: 4px;">
<span class="color-chip" style="background:#A5C9EB; border: 1px solid #7FA6CE;"></span>
Antisense Strand (3' &rarr; 5') [Right Ribbon]
</div>
</div>
<div class="label-block">
<div class="lbl-title">Base Pairs (Horizontal Rungs)</div>
<div class="lbl-item">
<span class="color-chip" style="background:linear-gradient(90deg, #DFD18D 50%, #2C7B47 50%);"></span>
Adenine (Yellow) &mdash; Thymine (Green)
</div>
<div class="lbl-item" style="margin-top: 6px;">
<span class="color-chip" style="background:linear-gradient(90deg, #DE6576 50%, #E18E29 50%);"></span>
Guanine (Pink) &mdash; Cytosine (Orange)
</div>
</div>
<div style="color:#6B7280; font-size:11px; margin-top:10px; line-height: 1.5;">
HOVER CURSOR OVER DNA RUNGS OR RIBBONS TO INSPECT BASE PAIRS<br>
AWAITING GENOMIC FASTA UPLOAD TO BEGIN ANALYSIS...
</div>
</div>
</div>
"""
    st.markdown(dna_landing_html, unsafe_allow_html=True)

else:
    firewall = GenomeFirewall()
    analysis = firewall.analyze_genome(uploaded_file)
    report = generate_susceptibility_report(analysis, infection_site=infection_site)
    df = pd.DataFrame(report)

    # Display Assembly Quality Control Warnings
    if not analysis["is_sufficient"]:
        st.markdown(
            f'<div class="alert-box-warning">'
            f'<strong>QUALITY CONTROL WARNING:</strong> {analysis["assembly_quality"]}<br>'
            f'Analysis is strictly restricted to this short fragment. The absence of detected markers in an incomplete assembly DOES NOT prove genome-wide absence of resistance.'
            f'</div>', 
            unsafe_allow_html=True
        )

    # Metrics
    total_screened = len(df)
    resistant_count = len(df[df["Prediction"].str.contains("Resistant")])
    inappropriate_count = len(df[df["Prediction"].str.contains("Not Applicable")])
    indeterminate_count = len(df[df["Prediction"].str.contains("Indeterminate|Insufficient")])

    st.markdown("##### EXECUTIVE ANALYSIS OVERVIEW")
    m1, m2, m3, m4 = st.columns(4)
    with m1:
        st.markdown(f'<div class="card-metric"><div class="metric-hdr">TOTAL AGENTS SCREENED</div><div class="metric-num" style="color:#A5C9EB;">{total_screened}</div></div>', unsafe_allow_html=True)
    with m2:
        st.markdown(f'<div class="card-metric"><div class="metric-hdr">RESISTANT (EXPECTED/PREDICTED)</div><div class="metric-num" style="color:#EF4444;">{resistant_count}</div></div>', unsafe_allow_html=True)
    with m3:
        st.markdown(f'<div class="card-metric"><div class="metric-hdr">NOT APPLICABLE / CONTRADICTED</div><div class="metric-num" style="color:#F59E0B;">{inappropriate_count}</div></div>', unsafe_allow_html=True)
    with m4:
        st.markdown(f'<div class="card-metric"><div class="metric-hdr">INDETERMINATE (REQUIRES AST)</div><div class="metric-num" style="color:#6B7280;">{indeterminate_count}</div></div>', unsafe_allow_html=True)

    st.write("")
    meta_1, meta_2, meta_3, meta_4 = st.columns(4)
    meta_1.caption(f"ANALYSIS ID: `{analysis['analysis_id']}`")
    meta_2.caption(f"ORGANISM: `{analysis['species']}`")
    meta_3.caption(f"GENOME SIZE: `{analysis['total_bp']:,} BP ({analysis['contig_count']} CONTIGS)`")
    meta_4.caption(f"INFECTION SITE: `{infection_site.upper()}`")

    st.divider()

    # Graphical Dashboard
    st.markdown("##### CLINICAL GRAPHICAL ANALYTICS")
    chart_col1, chart_col2 = st.columns(2)

    with chart_col1:
        donut_labels = ['Resistant', 'Not Applicable', 'Indeterminate / Unconfirmed']
        donut_values = [resistant_count, inappropriate_count, indeterminate_count]
        donut_colors = ['#EF4444', '#F59E0B', '#6B7280']

        fig_donut = go.Figure(data=[go.Pie(
            labels=donut_labels,
            values=donut_values,
            hole=.65,
            marker=dict(colors=donut_colors, line=dict(color='#000000', width=2)),
            textinfo='label+percent',
            textfont=dict(family="JetBrains Mono", size=11, color="#E5E7EB"),
            hovertemplate="<b>%{label}</b>: %{value} Agents<extra></extra>"
        )])
        fig_donut.update_layout(
            title=dict(text="PHENOTYPIC CATEGORY DISTRIBUTION", font=dict(family="JetBrains Mono", size=12, color="#9CA3AF")),
            paper_bgcolor="#000000",
            plot_bgcolor="#000000",
            font=dict(family="JetBrains Mono, monospace", color="#E5E7EB"),
            showlegend=False,
            height=260,
            margin=dict(l=20, r=20, t=40, b=20)
        )
        st.plotly_chart(fig_donut, use_container_width=True)

    with chart_col2:
        categories = ['Penicillins', 'Cephalosporins', 'Carbapenems', 'Fluoroquinolones', 'Aminoglycosides', 'Polymyxins']
        risk_scores = []
        for cat in categories:
            cat_rows = [r for r in report if cat.lower() in r.get("Class", "").lower()]
            if cat_rows:
                r_count = sum(1 for r in cat_rows if "Resistant" in r["Prediction"])
                score = (r_count / len(cat_rows)) * 100
            else:
                score = 0.0
            risk_scores.append(score)

        fig_radar = go.Figure()
        fig_radar.add_trace(go.Scatterpolar(
            r=risk_scores,
            theta=categories,
            fill='toself',
            fillcolor='rgba(239, 68, 68, 0.25)',
            line=dict(color='#EF4444', width=2),
            marker=dict(size=6, color='#EF4444'),
            hovertemplate="<b>%{theta}</b>: %{r:.0f}% Resistance Risk<extra></extra>"
        ))
        fig_radar.update_layout(
            polar=dict(
                radialaxis=dict(visible=True, range=[0, 100], gridcolor='#1F2937', color='#6B7280'),
                angularaxis=dict(gridcolor='#1F2937', color='#E5E7EB'),
                bgcolor='#0A0A0A'
            ),
            title=dict(text="DRUG CLASS RESISTANCE RISK (%)", font=dict(family="JetBrains Mono", size=12, color="#9CA3AF")),
            paper_bgcolor="#000000",
            font=dict(family="JetBrains Mono, monospace", color="#E5E7EB"),
            showlegend=False,
            height=260,
            margin=dict(l=30, r=30, t=40, b=20)
        )
        st.plotly_chart(fig_radar, use_container_width=True)

    # Locus Position Map
    if analysis["detected_genes"]:
        st.markdown("##### GENOMIC LOCUS POSITION MAP")
        gene_names, gene_lengths, gene_starts, gene_colors, hover_texts = [], [], [], [], []

        for gene in analysis["detected_genes"]:
            length_bp = gene['end_pos'] - gene['start_pos']
            gene_names.append(gene['name'])
            gene_lengths.append(length_bp)
            gene_starts.append(gene['start_pos'])
            gene_colors.append('#EF4444')
            hover_texts.append(f"<b>{gene['name']}</b><br>Class: {gene['drug_class']}<br>Locus: {gene['start_pos']:,} - {gene['end_pos']:,} bp")

        fig_locus = go.Figure(data=[go.Bar(
            x=gene_lengths,
            y=gene_names,
            base=gene_starts,
            orientation='h',
            marker=dict(color=gene_colors, line=dict(color='#000000', width=1)),
            hoverinfo='text',
            hovertext=hover_texts
        )])
        fig_locus.update_layout(
            title=dict(text="DETECTED MARKER LOCI COORDINATES (BP)", font=dict(family="JetBrains Mono", size=12, color="#9CA3AF")),
            paper_bgcolor="#000000",
            plot_bgcolor="#0A0A0A",
            xaxis=dict(title="Base Pair Position", gridcolor="#1F2937", color="#9CA3AF"),
            yaxis=dict(title="Marker", gridcolor="#1F2937", color="#9CA3AF"),
            font=dict(family="JetBrains Mono, monospace", color="#E5E7EB"),
            showlegend=False,
            height=220,
            margin=dict(l=20, r=20, t=40, b=30)
        )
        st.plotly_chart(fig_locus, use_container_width=True)

    st.divider()

    # Section 1: Detected Markers
    st.markdown("##### 1. DETECTED RESISTANCE GENE MARKERS")
    if analysis["detected_genes"]:
        gene_df = pd.DataFrame(analysis["detected_genes"])[["name", "drug_class", "start_pos", "end_pos", "identity_pct", "ref_db"]]
        gene_df.columns = ["Gene Marker", "Drug Class Targeted", "Start Position (bp)", "End Position (bp)", "Sequence Identity %", "Source DB"]
        st.dataframe(gene_df, width="stretch")
    else:
        st.info("No known primary resistance gene markers identified in target catalog.")

    st.write("")

    # Section 2: Matrix
    st.markdown("##### 2. ANTIMICROBIAL EVALUATION & APPLICABILITY MATRIX")
    matrix_df = df[["Antibiotic", "Prediction", "Confidence", "Primary Determinant", "PKPD_Notes"]]
    matrix_df.columns = ["Antibiotic", "Evaluation Category", "Confidence / Standard", "Primary Determinant", "PK/PD & Applicability Context"]
    st.dataframe(matrix_df, width="stretch")

    # Section 3: Exports
    st.markdown("##### 3. EXPORT RESEARCH REPORTS")
    exp_col1, exp_col2 = st.columns(2)
    with exp_col1:
        csv_df = df[["Antibiotic", "Prediction", "Confidence", "Primary Determinant", "Mechanism Explanation", "PKPD_Notes"]]
        csv_data = csv_df.to_csv(index=False).encode("utf-8")
        st.download_button(
            label="DOWNLOAD ANALYSIS DATA (CSV)",
            data=csv_data,
            file_name=f"{analysis['analysis_id']}_report.csv",
            mime="text/csv",
        )

    with exp_col2:
        pdf_bytes = generate_clinical_pdf(analysis, report, infection_site=infection_site)
        st.download_button(
            label="DOWNLOAD RESARCH REPORT (PDF)",
            data=pdf_bytes,
            file_name=f"{analysis['analysis_id']}_research_report.pdf",
            mime="application/pdf"
        )