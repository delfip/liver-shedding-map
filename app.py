"""Web page of the liver shedding map simulator. Start: streamlit run app.py"""

import numpy as np
import pandas as pd
import streamlit as st

from shedmap import (GENES, LIVER_SHARES, Tissue, average_error, bootstrap_interval,
                     error_by_liver_share, estimate, simulate_plasma)
from shedmap.genes import LIVER_GENES
from shedmap.plots import plasma_dots, reliability_curve, share_bars, tissue_map

PATTERNS = {  # central, mid, portal
    "Central": (80, 15, 5),
    "Mid": (10, 80, 10),
    "Portal": (5, 15, 80),
    "Everywhere": (50, 50, 50),
    "Central and portal": (70, 5, 70),
}
SLIDERS = ("central", "mid", "portal")
REPEATS = 100  # simulated samples per point in the "How reliable?" tab


@st.cache_resource
def get_tissue():
    return Tissue()


@st.cache_data(max_entries=200, show_spinner="Simulating many samples...")
def get_reliability(death, depth, distortion, seed):
    return error_by_liver_share(get_tissue(), death, depth, distortion,
                                np.random.default_rng(seed), repeats=REPEATS)


def apply_pattern():
    for key, value in zip(SLIDERS, PATTERNS[st.session_state.pattern]):
        st.session_state[key] = value


st.set_page_config(page_title="Liver shedding map simulator", layout="wide")
st.title("Liver shedding map simulator")
st.write("Choose where liver cells are dying. The app simulates the RNA they release into "
         "the blood, then tries to find the location again **from the blood sample alone**.")
st.caption("All numbers are made up. For learning only, not for real samples or diagnosis.")

if "central" not in st.session_state:
    st.session_state.pattern = "Central"
    apply_pattern()

with st.sidebar:
    st.header("Where cells die")
    st.selectbox("Example pattern", list(PATTERNS), key="pattern", on_change=apply_pattern,
                 help="Fills in the three sliders. You can still move them afterwards.")
    death = [
        st.slider("Central cell death", 0, 100, key="central", help="Around the central vein"),
        st.slider("Mid cell death", 0, 100, key="mid"),
        st.slider("Portal cell death", 0, 100, key="portal", help="Near the lobule corners"),
    ]
    st.header("Blood sample")
    liver_percent = st.slider("Liver share of plasma RNA (%)", 1, 50, 10, key="liver_percent")
    depth = st.select_slider("Sequencing depth (RNA counts)",
                             [1_000, 3_000, 10_000, 30_000, 100_000, 300_000], 30_000,
                             format_func=lambda n: f"{n:,}", key="depth")
    distortion = st.slider("Gene-to-gene distortion", 0.0, 0.5, 0.1, 0.05,
                           help="Some RNAs survive better in blood than others.")
    seed = st.number_input("Random seed", 0, 9999, 1)

tissue = get_tissue()

if sum(death) == 0:
    st.info("No cells are dying, so there is no liver RNA to analyse. "
            "Move one of the cell death sliders above 0.")
    st.stop()

rng = np.random.default_rng(seed)
counts = simulate_plasma(tissue, death, liver_percent / 100, depth, distortion, rng)
try:
    result = estimate(tissue, counts)
    interval = bootstrap_interval(tissue, counts, rng)
except ValueError as error:
    st.warning(f"Cannot estimate the pattern: {error}. Try more depth or a higher liver share.")
    st.stop()

true_share = np.array(death) / sum(death)
top = 100 * max(true_share.max(), result.zone_share.max())

left, right = st.columns(2)
with left:
    st.subheader("True map")
    st.pyplot(tissue_map(tissue, tissue.paint(true_share * 100),
                         "Share of cell death (%)", top))
with right:
    st.subheader("Map estimated from blood")
    st.pyplot(tissue_map(tissue, tissue.paint(result.zone_share * 100),
                         "Share of cell death (%)", top))
st.caption("White circles are central veins. Both maps use the same colour scale.")

shares_tab, reliable_tab, plasma_tab, gene_tab = st.tabs(
    ["Zone shares", "How reliable?", "Plasma profile", "Gene map"])
with shares_tab:
    st.pyplot(share_bars(true_share, result.zone_share, interval))
    error = average_error(true_share, result.zone_share)
    st.write(f"Average error: **{error:.1f} percentage points** per zone.")
    st.write(f"Liver share of plasma RNA: true **{liver_percent}%**, "
             f"estimated **{100 * result.liver_share:.1f}%**.")
    st.caption("Black lines: 90% bootstrap interval. It covers counting noise only, "
               "not the gene-to-gene distortion.")
with reliable_tab:
    st.write("One sample can be lucky or unlucky. Here the app simulates "
             f"**{REPEATS} samples for each liver share**, using your cell death, depth and "
             "distortion settings, and measures the average error of every one.")
    if st.toggle("Run the simulations", key="reliability"):
        errors = get_reliability(tuple(death), depth, distortion, seed)
        st.pyplot(reliability_curve(LIVER_SHARES, errors, liver_percent / 100))
        table = pd.DataFrame(errors.round(1), columns=["10th percentile", "median", "90th percentile"])
        table.insert(0, "liver share", [f"{share:.0%}" for share in LIVER_SHARES])
        with st.expander("Show as table"):
            st.dataframe(table, hide_index=True)
        st.caption("Lower is better: 0 is perfect, about 67 is the worst possible. The shaded "
                   "area leaves out the best 10% and the worst 10% of the samples.")
with plasma_tab:
    st.pyplot(plasma_dots(counts))
    table = pd.DataFrame({
        "gene": GENES,
        "source": ["liver" if gene in LIVER_GENES else "blood" for gene in GENES],
        "count": counts,
    })
    with st.expander("Show as table"):
        st.dataframe(table, hide_index=True)
    st.download_button("Download CSV", table.to_csv(index=False),
                       "simulated_plasma.csv", "text/csv")
with gene_tab:
    gene = st.selectbox("Gene", LIVER_GENES)
    activity = tissue.expression[:, GENES.index(gene)].reshape(tissue.shape)
    st.pyplot(tissue_map(tissue, activity * 100, f"{gene}, % of the spot's RNA"),
              width=600)
