import io
from reportlab.lib.pagesizes import letter
from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Table, TableStyle
from reportlab.platypus.flowables import HRFlowable
from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
from reportlab.lib import colors

def generate_clinical_pdf(analysis, report, infection_site="Systemic / General"):
    buffer = io.BytesIO()
    doc = SimpleDocTemplate(
        buffer,
        pagesize=letter,
        rightMargin=36,
        leftMargin=36,
        topMargin=36,
        bottomMargin=36
    )
    story = []
    styles = getSampleStyleSheet()

    title_style = ParagraphStyle(
        'DocTitle',
        parent=styles['Normal'],
        fontName='Helvetica-Bold',
        fontSize=14,
        leading=16,
        textColor=colors.HexColor('#0F172A')
    )
    subtitle_style = ParagraphStyle(
        'SubTitle',
        parent=styles['Normal'],
        fontName='Helvetica',
        fontSize=8,
        leading=10,
        textColor=colors.HexColor('#475569')
    )
    alert_style = ParagraphStyle(
        'AlertBox',
        parent=styles['Normal'],
        fontName='Helvetica-Bold',
        fontSize=8,
        leading=11,
        textColor=colors.HexColor('#991B1B')
    )
    h2_style = ParagraphStyle(
        'H2',
        parent=styles['Normal'],
        fontName='Helvetica-Bold',
        fontSize=9,
        leading=12,
        textColor=colors.HexColor('#1E293B'),
        spaceBefore=6,
        spaceAfter=4
    )
    body_style = ParagraphStyle(
        'Body',
        parent=styles['Normal'],
        fontName='Helvetica',
        fontSize=7.5,
        leading=9.5,
        textColor=colors.HexColor('#334155')
    )
    header_cell_style = ParagraphStyle(
        'HeaderCell',
        parent=styles['Normal'],
        fontName='Helvetica-Bold',
        fontSize=7.5,
        leading=9.5,
        textColor=colors.white
    )

    # Document Header
    story.append(Paragraph("GENOME FIREWALL — GENOMIC RESISTANCE ANALYSIS REPORT", title_style))
    story.append(Paragraph(f"RESEARCH & DEMONSTRATION USE ONLY // ANALYSIS ID: {analysis.get('analysis_id', 'N/A')} // SITE: {infection_site.upper()}", subtitle_style))
    story.append(Spacer(1, 4))
    story.append(HRFlowable(width="100%", thickness=1, color=colors.HexColor('#0F172A'), spaceBefore=0, spaceAfter=6))

    # Assembly Completeness Banner
    if not analysis.get("is_sufficient", False):
        alert_text = (
            f"<b>QUALITY CONTROL WARNING:</b> {analysis.get('assembly_quality', 'INSUFFICIENT DATA')}. "
            "Resistance analysis is limited to this fragment and CANNOT prove genome-wide absence of resistance."
        )
        t_alert = Table([[Paragraph(alert_text, alert_style)]], colWidths=[540])
        t_alert.setStyle(TableStyle([
            ('BACKGROUND', (0, 0), (-1, -1), colors.HexColor('#FEF2F2')),
            ('BOX', (0, 0), (-1, -1), 1, colors.HexColor('#F87171')),
            ('PADDING', (0, 0), (-1, -1), 6),
        ]))
        story.append(t_alert)
        story.append(Spacer(1, 6))

    # Metadata Grid
    meta_data = [
        [
            Paragraph(f"<b>Accession ID:</b> {analysis.get('accession_id', 'N/A')}", body_style),
            Paragraph(f"<b>Organism:</b> {analysis.get('species', 'N/A')}", body_style)
        ],
        [
            Paragraph(f"<b>Assembly Size:</b> {analysis.get('total_bp', 0):,} bp ({analysis.get('contig_count', 0)} contig[s])", body_style),
            Paragraph(f"<b>Standard Reference:</b> CLSI M100 / EUCAST 2026 Criteria", body_style)
        ]
    ]
    t_meta = Table(meta_data, colWidths=[270, 270])
    t_meta.setStyle(TableStyle([
        ('BACKGROUND', (0, 0), (-1, -1), colors.HexColor('#F8FAFC')),
        ('BOX', (0, 0), (-1, -1), 0.5, colors.HexColor('#CBD5E1')),
        ('INNERGRID', (0, 0), (-1, -1), 0.5, colors.HexColor('#E2E8F0')),
        ('PADDING', (0, 0), (-1, -1), 4),
    ]))
    story.append(t_meta)
    story.append(Spacer(1, 6))

    # Section 1: Detected Genes
    story.append(Paragraph("1. DETECTED RESISTANCE DETERMINANTS", h2_style))
    genes = analysis.get("detected_genes", [])
    if genes:
        gene_table_data = [[
            Paragraph("Gene Marker", header_cell_style),
            Paragraph("Target Class", header_cell_style),
            Paragraph("Identity %", header_cell_style),
            Paragraph("Locus Position (bp)", header_cell_style),
            Paragraph("Database", header_cell_style)
        ]]
        for g in genes:
            gene_table_data.append([
                Paragraph(str(g.get("name", "")), body_style),
                Paragraph(str(g.get("drug_class", "")), body_style),
                Paragraph(f"{g.get('identity_pct', 0):.1f}%", body_style),
                Paragraph(f"{g.get('start_pos', 0):,} - {g.get('end_pos', 0):,}", body_style),
                Paragraph(str(g.get("ref_db", "")), body_style)
            ])
        t_gene = Table(gene_table_data, colWidths=[100, 170, 70, 110, 90])
        t_gene.setStyle(TableStyle([
            ('BACKGROUND', (0, 0), (-1, 0), colors.HexColor('#1E293B')),
            ('ROWBACKGROUNDS', (0, 1), (-1, -1), [colors.white, colors.HexColor('#F8FAFC')]),
            ('BOX', (0, 0), (-1, -1), 0.5, colors.HexColor('#CBD5E1')),
            ('INNERGRID', (0, 0), (-1, -1), 0.5, colors.HexColor('#E2E8F0')),
            ('PADDING', (0, 0), (-1, -1), 3.5),
        ]))
        story.append(t_gene)
    else:
        story.append(Paragraph("No primary resistance determinants identified in target database catalog.", body_style))

    story.append(Spacer(1, 6))

    # Section 2: Susceptibility Matrix
    story.append(Paragraph("2. ANTIMICROBIAL EVALUATION & APPLICABILITY MATRIX", h2_style))
    matrix_data = [[
        Paragraph("Antibiotic", header_cell_style),
        Paragraph("Prediction", header_cell_style),
        Paragraph("Primary Marker", header_cell_style),
        Paragraph("PK/PD & Applicability Notes", header_cell_style)
    ]]
    for r in report:
        matrix_data.append([
            Paragraph(str(r.get("Antibiotic", "")), body_style),
            Paragraph(str(r.get("Prediction", "")), body_style),
            Paragraph(str(r.get("Primary Determinant", "None")), body_style),
            Paragraph(str(r.get("PKPD_Notes", "")), body_style)
        ])
    t_matrix = Table(matrix_data, colWidths=[100, 110, 120, 210])
    t_matrix.setStyle(TableStyle([
        ('BACKGROUND', (0, 0), (-1, 0), colors.HexColor('#0F172A')),
        ('ROWBACKGROUNDS', (0, 1), (-1, -1), [colors.white, colors.HexColor('#F8FAFC')]),
        ('BOX', (0, 0), (-1, -1), 0.5, colors.HexColor('#CBD5E1')),
        ('INNERGRID', (0, 0), (-1, -1), 0.5, colors.HexColor('#E2E8F0')),
        ('PADDING', (0, 0), (-1, -1), 3.5),
    ]))
    story.append(t_matrix)

    story.append(Spacer(1, 10))
    story.append(HRFlowable(width="100%", thickness=0.5, color=colors.HexColor('#94A3B8'), spaceBefore=2, spaceAfter=4))
    story.append(Paragraph("RESEARCH & DEMONSTRATION USE ONLY // NOT FOR STANDALONE CLINICAL DIAGNOSIS OR AST REPLACEMENT", subtitle_style))

    doc.build(story)
    buffer.seek(0)
    return buffer.getvalue()