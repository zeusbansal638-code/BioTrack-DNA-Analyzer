import streamlit as st
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go

from Bio.SeqUtils.ProtParam import ProteinAnalysis
from Bio.SeqUtils import molecular_weight
from io import StringIO
from datetime import datetime
import re


# ==========================================================
# PAGE CONFIGURATION
# ==========================================================

st.set_page_config(
    page_title="BioTrack | Protein Sequence Analyzer",
    page_icon="🧬",
    layout="wide",
    initial_sidebar_state="expanded"
)


# ==========================================================
# BIO TRACK BRANDING AND DESIGN
# ==========================================================

st.markdown("""
<style>

.stApp {
    background-color: #f4f8f8;
}

header {
    background-color: transparent;
}

.block-container {
    padding-top: 2rem;
    padding-bottom: 3rem;
    max-width: 1400px;
}

.main-title {
    font-size: 38px;
    font-weight: 800;
    color: #083d42;
    font-family: sans-serif;
}

.subtitle {
    font-size: 16px;
    color: #668083;
    margin-bottom: 25px;
}

.section-title {
    font-size: 23px;
    font-weight: 750;
    color: #087f73;
    margin-top: 25px;
    margin-bottom: 15px;
}

.metric-card {
    background: white;
    padding: 20px;
    border-radius: 12px;
    border: 1px solid #dce9e7;
    box-shadow: 0 4px 12px rgba(0,0,0,0.03);
}

.metric-label {
    color: #718589;
    font-size: 13px;
    font-weight: 600;
}

.metric-value {
    color: #087f73;
    font-size: 27px;
    font-weight: 800;
    margin-top: 7px;
}

div.stButton > button {
    background-color: #087f73;
    color: white;
    border-radius: 8px;
    border: none;
    padding: 12px 25px;
    font-weight: 700;
}

div.stButton > button:hover {
    background-color: #065d55;
    color: white;
}

footer {
    visibility: hidden;
}

</style>
""", unsafe_allow_html=True)


# ==========================================================
# HEADER
# ==========================================================

st.markdown(
    '<div class="main-title">🧬 BioTrack Protein Sequence Analyzer</div>',
    unsafe_allow_html=True
)

st.markdown(
    '<div class="subtitle">'
    'Protein Informatics | Sequence Analysis | Molecular Properties'
    '</div>',
    unsafe_allow_html=True
)

st.markdown("---")


# ==========================================================
# SIDEBAR
# ==========================================================

with st.sidebar:

    st.markdown("## 🧬 BioTrack")

    st.caption("Biotechnology & Research Intelligence")

    st.markdown("---")

    st.markdown("### Protein Analysis")

    st.write("• Sequence validation")
    st.write("• Amino acid composition")
    st.write("• Molecular weight")
    st.write("• Isoelectric point")
    st.write("• Hydropathicity")
    st.write("• Protein stability indicators")

    st.markdown("---")

    st.markdown("### Supported Input")

    st.write("FASTA files")
    st.write("Raw protein sequences")

    st.markdown("---")

    st.caption("BioTrack 2.0 | Protein Informatics")


# ==========================================================
# AMINO ACID INFORMATION
# ==========================================================

AMINO_ACIDS = list("ACDEFGHIKLMNPQRSTVWY")

AMINO_ACID_NAMES = {
    "A": "Alanine",
    "C": "Cysteine",
    "D": "Aspartic Acid",
    "E": "Glutamic Acid",
    "F": "Phenylalanine",
    "G": "Glycine",
    "H": "Histidine",
    "I": "Isoleucine",
    "K": "Lysine",
    "L": "Leucine",
    "M": "Methionine",
    "N": "Asparagine",
    "P": "Proline",
    "Q": "Glutamine",
    "R": "Arginine",
    "S": "Serine",
    "T": "Threonine",
    "V": "Valine",
    "W": "Tryptophan",
    "Y": "Tyrosine"
}


# ==========================================================
# SEQUENCE PROCESSING
# ==========================================================

def clean_sequence(raw_sequence):

    lines = raw_sequence.strip().splitlines()

    sequence_lines = []

    for line in lines:

        line = line.strip()

        if not line:
            continue

        if line.startswith(">"):
            continue

        sequence_lines.append(line)

    sequence = "".join(sequence_lines)

    sequence = re.sub(r"\s+", "", sequence)

    return sequence.upper()


def validate_sequence(sequence):

    if not sequence:

        return False, "Please enter a protein sequence."

    invalid = sorted(set(sequence) - set(AMINO_ACIDS))

    if invalid:

        return False, (
            "Invalid amino acid symbols detected: "
            + ", ".join(invalid)
            + ". Use the 20 standard amino acid letters."
        )

    if len(sequence) < 2:

        return False, "Please enter a sequence containing at least 2 amino acids."

    return True, "Valid protein sequence."


# ==========================================================
# PROTEIN ANALYSIS
# ==========================================================

def analyze_protein(sequence):

    protein = ProteinAnalysis(sequence)

    total_length = len(sequence)

    counts = {
        aa: sequence.count(aa)
        for aa in AMINO_ACIDS
    }

    composition = {
        aa: (counts[aa] / total_length) * 100
        for aa in AMINO_ACIDS
    }

    molecular_mass = protein.molecular_weight()

    isoelectric_point = protein.isoelectric_point()

    gravy_score = protein.gravy()

    aromaticity = protein.aromaticity()

    instability_index = protein.instability_index()

    secondary_structure = protein.secondary_structure_fraction()

    charged_residues = (
        counts["D"] +
        counts["E"] +
        counts["K"] +
        counts["R"] +
        counts["H"]
    )

    acidic_residues = counts["D"] + counts["E"]

    basic_residues = counts["K"] + counts["R"] + counts["H"]

    hydrophobic_residues = (
        counts["A"] +
        counts["V"] +
        counts["I"] +
        counts["L"] +
        counts["M"] +
        counts["F"] +
        counts["W"]
    )

    return {

        "length": total_length,

        "counts": counts,

        "composition": composition,

        "molecular_weight": molecular_mass,

        "isoelectric_point": isoelectric_point,

        "gravy": gravy_score,

        "aromaticity": aromaticity,

        "instability_index": instability_index,

        "secondary_structure": secondary_structure,

        "charged_residues": charged_residues,

        "acidic_residues": acidic_residues,

        "basic_residues": basic_residues,

        "hydrophobic_residues": hydrophobic_residues

    }


# ==========================================================
# INPUT SECTION
# ==========================================================

st.markdown(
    '<div class="section-title">01 | Protein Sequence Input</div>',
    unsafe_allow_html=True
)

input_method = st.radio(
    "Choose input method",
    ["Paste Sequence", "Upload FASTA File"],
    horizontal=True
)

raw_sequence = ""

if input_method == "Paste Sequence":

    raw_sequence = st.text_area(
        "Enter your protein sequence",
        height=180,
        placeholder="Example: MKWVTFISLLLLFSSAYSR..."
    )

else:

    uploaded_file = st.file_uploader(
        "Upload a protein FASTA file",
        type=["fasta", "fa", "txt", "faa"]
    )

    if uploaded_file is not None:

        raw_sequence = uploaded_file.getvalue().decode(
            "utf-8",
            errors="replace"
        )


# ==========================================================
# ANALYSIS BUTTON
# ==========================================================

if st.button("Analyze Protein Sequence", use_container_width=True):

    sequence = clean_sequence(raw_sequence)

    is_valid, message = validate_sequence(sequence)

    if not is_valid:

        st.error(message)

    else:

        with st.spinner("Analysing protein sequence..."):

            try:

                results = analyze_protein(sequence)

                st.session_state["protein_results"] = results

                st.session_state["protein_sequence"] = sequence

                st.success("Protein sequence analysis completed successfully!")

            except Exception as error:

                st.error(f"Analysis error: {error}")


# ==========================================================
# RESULTS
# ==========================================================

if "protein_results" in st.session_state:

    results = st.session_state["protein_results"]

    sequence = st.session_state["protein_sequence"]

    st.markdown("---")

    st.markdown(
        '<div class="section-title">02 | Protein Analysis Results</div>',
        unsafe_allow_html=True
    )

    # ------------------------------------------------------
    # SEQUENCE DISPLAY
    # ------------------------------------------------------

    with st.expander("View Submitted Protein Sequence", expanded=False):

        st.code(sequence, language=None)

    # ------------------------------------------------------
    # MAIN METRICS
    # ------------------------------------------------------

    col1, col2, col3, col4 = st.columns(4)

    with col1:

        st.metric(
            "Protein Length",
            f"{results['length']} aa"
        )

    with col2:

        st.metric(
            "Molecular Weight",
            f"{results['molecular_weight']:,.2f} Da"
        )

    with col3:

        st.metric(
            "Isoelectric Point",
            f"{results['isoelectric_point']:.2f}"
        )

    with col4:

        st.metric(
            "GRAVY Score",
            f"{results['gravy']:.4f}"
        )

    # ------------------------------------------------------
    # COMPOSITION TABLE
    # ------------------------------------------------------

    st.markdown(
        '<div class="section-title">03 | Amino Acid Composition</div>',
        unsafe_allow_html=True
    )

    composition_df = pd.DataFrame({

        "Amino Acid": AMINO_ACIDS,

        "Name": [
            AMINO_ACID_NAMES[aa]
            for aa in AMINO_ACIDS
        ],

        "Count": [
            results["counts"][aa]
            for aa in AMINO_ACIDS
        ],

        "Percentage (%)": [
            round(results["composition"][aa], 2)
            for aa in AMINO_ACIDS
        ]

    })

    composition_df = composition_df.sort_values(
        by="Count",
        ascending=False
    )

    st.dataframe(
        composition_df,
        use_container_width=True,
        hide_index=True
    )

    # ------------------------------------------------------
    # VISUALIZATION
    # ------------------------------------------------------

    st.markdown(
        '<div class="section-title">04 | Protein Composition Visualization</div>',
        unsafe_allow_html=True
    )

    chart_col1, chart_col2 = st.columns(2)

    with chart_col1:

        fig_bar = px.bar(
            composition_df,
            x="Amino Acid",
            y="Count",
            color="Count",
            title="Amino Acid Distribution",
            hover_data=["Name", "Percentage (%)"],
            color_continuous_scale="Teal"
        )

        fig_bar.update_layout(
            plot_bgcolor="white",
            paper_bgcolor="white",
            xaxis_title="Amino Acid",
            yaxis_title="Number of Residues"
        )

        st.plotly_chart(
            fig_bar,
            use_container_width=True
        )

    with chart_col2:

        nonzero_df = composition_df[
            composition_df["Count"] > 0
        ]

        fig_pie = px.pie(
            nonzero_df,
            names="Amino Acid",
            values="Count",
            title="Protein Amino Acid Composition",
            hole=0.45
        )

        st.plotly_chart(
            fig_pie,
            use_container_width=True
        )

    # ------------------------------------------------------
    # PROTEIN PROPERTIES
    # ------------------------------------------------------

    st.markdown(
        '<div class="section-title">05 | Physicochemical Properties</div>',
        unsafe_allow_html=True
    )

    property_col1, property_col2, property_col3 = st.columns(3)

    with property_col1:

        st.metric(
            "Aromaticity",
            f"{results['aromaticity']:.4f}"
        )

    with property_col2:

        st.metric(
            "Instability Index",
            f"{results['instability_index']:.2f}"
        )

    with property_col3:

        st.metric(
            "Charged Residues",
            results["charged_residues"]
        )

    st.markdown("#### Residue Classification")

    residue_col1, residue_col2, residue_col3 = st.columns(3)

    with residue_col1:

        st.metric(
            "Acidic Residues (D + E)",
            results["acidic_residues"]
        )

    with residue_col2:

        st.metric(
            "Basic Residues (K + R + H)",
            results["basic_residues"]
        )

    with residue_col3:

        st.metric(
            "Selected Hydrophobic Residues",
            results["hydrophobic_residues"]
        )

    # ------------------------------------------------------
    # SECONDARY STRUCTURE PROPENSITY
    # ------------------------------------------------------

    st.markdown(
        '<div class="section-title">06 | Secondary Structure Propensity</div>',
        unsafe_allow_html=True
    )

    structure_names = [
        "Helix",
        "Turn",
        "Sheet"
    ]

    structure_values = [
        results["secondary_structure"][0],
        results["secondary_structure"][1],
        results["secondary_structure"][2]
    ]

    structure_df = pd.DataFrame({

        "Structure": structure_names,

        "Fraction": structure_values

    })

    fig_structure = px.bar(
        structure_df,
        x="Structure",
        y="Fraction",
        color="Structure",
        title="Predicted Structural Propensity Indicators"
    )

    st.plotly_chart(
        fig_structure,
        use_container_width=True
    )

    # ------------------------------------------------------
    # INTERPRETATION
    # ------------------------------------------------------

    st.markdown(
        '<div class="section-title">07 | Analytical Interpretation</div>',
        unsafe_allow_html=True
    )

    if results["gravy"] > 0:

        st.info(
            "The positive GRAVY score indicates that the sequence "
            "is relatively hydrophobic on average."
        )

    elif results["gravy"] < 0:

        st.info(
            "The negative GRAVY score indicates that the sequence "
            "is relatively hydrophilic on average."
        )

    else:

        st.info(
            "The GRAVY score is approximately zero, indicating "
            "a balanced average hydropathicity."
        )

    if results["instability_index"] < 40:

        st.write(
            "The instability index is below 40. "
            "Under the conventional ProtParam interpretation, "
            "this suggests a potentially stable protein."
        )

    else:

        st.write(
            "The instability index is 40 or above. "
            "Under the conventional ProtParam interpretation, "
            "this suggests a potentially unstable protein."
        )

    st.write(
        f"The estimated isoelectric point is "
        f"{results['isoelectric_point']:.2f}. "
        "At approximately this pH, the protein has a net charge "
        "close to zero under the calculation model."
    )

    # ------------------------------------------------------
    # REPORT GENERATION
    # ------------------------------------------------------

    st.markdown(
        '<div class="section-title">08 | Download Analysis Report</div>',
        unsafe_allow_html=True
    )

    report = []

    report.append("BIOTRACK PROTEIN SEQUENCE ANALYSIS REPORT")

    report.append("=" * 55)

    report.append(
        f"Generated: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}"
    )

    report.append("")

    report.append("PROTEIN SEQUENCE")

    report.append(sequence)

    report.append("")

    report.append("GENERAL PROPERTIES")

    report.append(f"Length: {results['length']} amino acids")

    report.append(
        f"Molecular Weight: {results['molecular_weight']:.2f} Da"
    )

    report.append(
        f"Isoelectric Point: {results['isoelectric_point']:.4f}"
    )

    report.append(f"GRAVY: {results['gravy']:.4f}")

    report.append(f"Aromaticity: {results['aromaticity']:.4f}")

    report.append(
        f"Instability Index: {results['instability_index']:.4f}"
    )

    report.append("")

    report.append("AMINO ACID COMPOSITION")

    for aa in AMINO_ACIDS:

        report.append(
            f"{aa} - {AMINO_ACID_NAMES[aa]}: "
            f"{results['counts'][aa]} "
            f"({results['composition'][aa]:.2f}%)"
        )

    report.append("")

    report.append("SECONDARY STRUCTURE PROPENSITY")

    report.append(
        f"Helix: {structure_values[0]:.4f}"
    )

    report.append(
        f"Turn: {structure_values[1]:.4f}"
    )

    report.append(
        f"Sheet: {structure_values[2]:.4f}"
    )

    report.append("")

    report.append(
        "DISCLAIMER: These are computational estimates based "
        "on sequence-derived physicochemical models. They do not "
        "replace experimental protein characterisation or "
        "structural prediction."
    )

    report_text = "\n".join(report)

    st.download_button(
        label="Download Protein Analysis Report",
        data=report_text,
        file_name="BioTrack_Protein_Analysis_Report.txt",
        mime="text/plain",
        use_container_width=True
    )


# ==========================================================
# FOOTER
# ==========================================================

st.markdown("---")

st.markdown(
    """
    <div style="text-align:center; color:#718589; padding:20px;">

        <h3 style="color:#087f73;">BioTrack.</h3>

        <p>Advancing Biotechnology Through Data & Intelligence.</p>

        <p>
        Independent Student-Led Research Initiative | 2026
        </p>

        <p style="font-size:12px;">
        Educational and research purposes only.
        Not intended for clinical or diagnostic decisions.
        </p>

    </div>
    """,
    unsafe_allow_html=True
)