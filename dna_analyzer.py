import streamlit as st
import pandas as pd

# ==========================================
# BIOTRACK DNA SEQUENCE ANALYZER
# ==========================================

st.set_page_config(
    page_title="BioTrack | DNA Sequence Analyzer",
    page_icon="🧬",
    layout="wide"
)

# ==========================================
# DESIGN
# ==========================================

st.markdown("""
<style>
.stApp {
    background-color: #f3f8f7;
}

h1, h2, h3 {
    color: #092f35;
}

.stButton button {
    background-color: #087f73;
    color: white;
    border-radius: 8px;
    border: none;
    padding: 10px 25px;
}

.stButton button:hover {
    background-color: #092f35;
    color: white;
}
</style>
""", unsafe_allow_html=True)


# ==========================================
# GENETIC CODE
# ==========================================

CODON_TABLE = {
    "TTT": "F", "TTC": "F",
    "TTA": "L", "TTG": "L",
    "TCT": "S", "TCC": "S",
    "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y",
    "TAA": "*", "TAG": "*",
    "TGT": "C", "TGC": "C",
    "TGA": "*", "TGG": "W",

    "CTT": "L", "CTC": "L",
    "CTA": "L", "CTG": "L",
    "CCT": "P", "CCC": "P",
    "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H",
    "CAA": "Q", "CAG": "Q",
    "CGT": "R", "CGC": "R",
    "CGA": "R", "CGG": "R",

    "ATT": "I", "ATC": "I",
    "ATA": "I", "ATG": "M",
    "ACT": "T", "ACC": "T",
    "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N",
    "AAA": "K", "AAG": "K",
    "AGT": "S", "AGC": "S",
    "AGA": "R", "AGG": "R",

    "GTT": "V", "GTC": "V",
    "GTA": "V", "GTG": "V",
    "GCT": "A", "GCC": "A",
    "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D",
    "GAA": "E", "GAG": "E",
    "GGT": "G", "GGC": "G",
    "GGA": "G", "GGG": "G"
}


# ==========================================
# FUNCTIONS
# ==========================================

def reverse_complement(dna):

    complement = {
        "A": "T",
        "T": "A",
        "G": "C",
        "C": "G"
    }

    return "".join(
        complement[base]
        for base in reversed(dna)
    )


def translate_dna(dna, frame=0):

    protein = ""

    for i in range(frame, len(dna) - 2, 3):

        codon = dna[i:i+3]

        amino_acid = CODON_TABLE.get(codon)

        if amino_acid == "*":
            break

        protein += amino_acid

    return protein


def find_orfs(sequence, strand):

    results = []

    for frame in range(3):

        i = frame

        while i <= len(sequence) - 3:

            codon = sequence[i:i+3]

            if codon == "ATG":

                j = i + 3

                while j <= len(sequence) - 3:

                    stop_codon = sequence[j:j+3]

                    if stop_codon in ["TAA", "TAG", "TGA"]:

                        orf_sequence = sequence[i:j+3]

                        results.append({
                            "Strand": strand,
                            "Frame": f"+{frame + 1}",
                            "Start Position": i + 1,
                            "End Position": j + 3,
                            "Length (bp)": len(orf_sequence),
                            "DNA Sequence": orf_sequence
                        })

                        break

                    j += 3

                i += 3

            else:

                i += 3

    return results


def gc_windows(sequence, window_size):

    results = []

    for i in range(0, len(sequence) - window_size + 1):

        window = sequence[i:i + window_size]

        gc = (
            (window.count("G") + window.count("C"))
            / window_size
        ) * 100

        results.append({
            "Position": i + 1,
            "GC Content": gc
        })

    return pd.DataFrame(results)


# ==========================================
# HEADER
# ==========================================

st.title("🧬 BioTrack | DNA Sequence Analyzer")

st.caption(
    "BIOTRACK RESEARCH MODULE | BIOINFORMATICS"
)

st.markdown("---")

st.write(
    "An integrated computational biology tool for "
    "DNA sequence analysis, transcription, translation "
    "and open reading frame detection."
)


# ==========================================
# INPUT
# ==========================================

st.subheader("Enter DNA Sequence")

sequence = st.text_area(
    "Paste your DNA sequence below:",
    placeholder="Example: ATGCGATCGTAGCTAGCTAG",
    height=150
)

window_size = st.number_input(
    "GC Visualization Window Size (bp)",
    min_value=1,
    max_value=10000,
    value=50
)


# ==========================================
# ANALYSIS BUTTON
# ==========================================

if st.button("Analyze DNA Sequence"):

    if not sequence.strip():

        st.warning("Please enter a DNA sequence.")

    else:

        dna = "".join(sequence.upper().split())

        valid_characters = set("ATGC")

        invalid = set(dna) - valid_characters

        if invalid:

            st.error(
                "Invalid DNA characters detected: "
                + ", ".join(sorted(invalid))
            )

        else:

            # ==================================
            # BASIC STATISTICS
            # ==================================

            length = len(dna)

            count_a = dna.count("A")
            count_t = dna.count("T")
            count_g = dna.count("G")
            count_c = dna.count("C")

            gc_content = (
                (count_g + count_c) / length
            ) * 100

            at_content = (
                (count_a + count_t) / length
            ) * 100

            # ==================================
            # REVERSE COMPLEMENT
            # ==================================

            reverse = reverse_complement(dna)

            # ==================================
            # DNA TO RNA
            # ==================================

            rna = dna.replace("T", "U")

            # ==================================
            # PROTEIN TRANSLATION
            # ==================================

            st.markdown("---")

            st.header("1. Sequence Statistics")

            col1, col2, col3 = st.columns(3)

            col1.metric("Sequence Length", f"{length} bp")
            col2.metric("GC Content", f"{gc_content:.2f}%")
            col3.metric("AT Content", f"{at_content:.2f}%")

            st.markdown("---")

            # ==================================
            # NUCLEOTIDE COMPOSITION
            # ==================================

            st.header("2. Nucleotide Composition")

            composition = pd.DataFrame({
                "Nucleotide": ["A", "T", "G", "C"],
                "Count": [
                    count_a,
                    count_t,
                    count_g,
                    count_c
                ]
            })

            col1, col2 = st.columns(2)

            with col1:

                st.bar_chart(
                    composition.set_index("Nucleotide")
                )

            with col2:

                st.dataframe(
                    composition,
                    use_container_width=True,
                    hide_index=True
                )

            # ==================================
            # REVERSE COMPLEMENT
            # ==================================

            st.markdown("---")

            st.header("3. Reverse Complement Analysis")

            st.write("Original DNA Sequence")

            st.code(dna)

            st.write("Reverse Complement")

            st.code(reverse)

            # ==================================
            # RNA TRANSCRIPTION
            # ==================================

            st.markdown("---")

            st.header("4. DNA-to-RNA Transcription")

            st.write("Transcribed RNA Sequence")

            st.code(rna)

            # ==================================
            # PROTEIN TRANSLATION
            # ==================================

            st.markdown("---")

            st.header("5. Protein Translation")

            frame = st.selectbox(
                "Select Reading Frame",
                [0, 1, 2],
                format_func=lambda x: f"Frame {x + 1}"
            )

            protein = translate_dna(dna, frame)

            if protein:

                st.write("Translated Protein Sequence")

                st.code(protein)

                st.metric(
                    "Amino Acids",
                    len(protein)
                )

            else:

                st.info(
                    "No complete codons produced an amino acid "
                    "in this reading frame."
                )

            # ==================================
            # ORF DETECTION
            # ==================================

            st.markdown("---")

            st.header("6. Open Reading Frame Detection")

            forward_orfs = find_orfs(dna, "+")

            reverse_orfs = find_orfs(reverse, "-")

            all_orfs = forward_orfs + reverse_orfs

            if all_orfs:

                orf_df = pd.DataFrame(all_orfs)

                st.success(
                    f"{len(all_orfs)} complete ORF(s) detected."
                )

                st.dataframe(
                    orf_df,
                    use_container_width=True,
                    hide_index=True
                )

            else:

                st.info(
                    "No complete ORFs detected using "
                    "ATG start and TAA, TAG or TGA stop codons."
                )

            # ==================================
            # GC VISUALIZATION
            # ==================================

            st.markdown("---")

            st.header("7. GC Content Visualization")

            actual_window = min(int(window_size), length)

            if length >= 2:

                gc_df = gc_windows(
                    dna,
                    actual_window
                )

                if not gc_df.empty:

                    st.line_chart(
                        gc_df.set_index("Position")
                    )

                    st.caption(
                        f"Sliding window size: {actual_window} bp"
                    )

                else:

                    st.info(
                        "Not enough sequence data for visualization."
                    )

            else:

                st.info(
                    "Enter at least 2 nucleotides for GC visualization."
                )

            # ==================================
            # RESEARCH REPORT
            # ==================================

            st.markdown("---")

            st.header("8. Download Research Report")

            report = f"""
BIOTRACK DNA SEQUENCE ANALYSIS REPORT

==========================================

BASIC STATISTICS

Sequence Length: {length} bp

Adenine (A): {count_a}
Thymine (T): {count_t}
Guanine (G): {count_g}
Cytosine (C): {count_c}

GC Content: {gc_content:.2f}%
AT Content: {at_content:.2f}%

==========================================

ORIGINAL DNA SEQUENCE

{dna}

==========================================

REVERSE COMPLEMENT

{reverse}

==========================================

RNA TRANSCRIPTION

{rna}

==========================================

PROTEIN TRANSLATION

Reading Frame: {frame + 1}

{protein}

==========================================

OPEN READING FRAMES

Total Complete ORFs: {len(all_orfs)}

{pd.DataFrame(all_orfs).to_string(index=False) if all_orfs else "No complete ORFs detected."}

==========================================

DISCLAIMER

This tool is intended for educational and
research purposes. Results are computational
analyses and should not be treated as clinical
or diagnostic interpretations.

BioTrack
Advancing Biotechnology Through Data & Intelligence.
"""

            st.download_button(
                label="Download Complete Research Report",
                data=report,
                file_name="BioTrack_Complete_DNA_Report.txt",
                mime="text/plain"
            )


# ==========================================
# FOOTER
# ==========================================

st.markdown("---")

st.caption(
    "BioTrack | Advancing Biotechnology Through Data & Intelligence"
)

st.info(
    "Educational research tool. ORF detection uses the standard "
    "genetic code and ATG start codons. Protein translation "
    "uses the selected forward reading frame. These results "
    "are not clinical interpretations."
)