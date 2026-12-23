# Liver shedding map simulator

When cells die, they release RNA into the blood. This is **cell-free RNA (cfRNA)**.
Liver cells use different genes depending on where they sit in the tissue, so the
cfRNA in a blood sample carries a hint about *where* in the liver cells are dying.

This small web app lets you play with that idea:

1. You choose where liver cells are dying, using three sliders.
2. The app simulates the blood (plasma) sample this would produce.
3. The app then looks **only at the simulated blood sample** and tries to work out
   where the cells were dying.
4. You compare the estimated map with the true one.

![Screenshot of the app](docs/screenshot.png)

> **All data in this project are made up.** The gene names are real, but their
> numbers are invented for illustration. There are no patient data here, and the
> app must not be used for diagnosis or to analyse real samples.

## Background in one minute

The liver is built from many small repeating units called **lobules**, drawn here as
hexagons. Blood enters at the corners (the **portal** side) and leaves through a vein
in the middle (the **central** side). The app splits this path into three equal parts:

| Zone | Where | Example genes in the app |
|---|---|---|
| Central | around the central vein | CYP2E1, CYP1A2, GLUL |
| Mid | in between | HAMP, IGFBP2 |
| Portal | near the corners | HAL, SDS, PCK1 |

Blood cells also release RNA, usually far more than the liver does. The app adds this
background (genes such as HBB and PPBP), which makes the problem harder.

## Input and output

- **Input:** no files are needed. You set everything with sliders in the browser.
- **Output:** maps and charts on the page, plus the simulated blood sample as a CSV file with
  three columns: `gene`, `source` (liver or blood) and `count`.

## Install and run

You need Python 3.10 or newer. To download the project, install it and start it:

```bash
git clone https://github.com/delfip/liver-shedding-map.git
cd liver-shedding-map
python -m venv .venv
source .venv/bin/activate        # Windows: .venv\Scripts\activate
pip install -r requirements.txt
streamlit run app.py
```

The app opens in your browser, usually at <http://localhost:8501>.

## How to use it

| Control | Meaning |
|---|---|
| Example pattern | Fills in the three sliders for you |
| Central / Mid / Portal cell death | How strongly cells die in each zone, from 0 to 100 |
| Liver share of plasma RNA | How much of the RNA in the blood comes from the liver |
| Sequencing depth | How many RNA molecules are counted. More counts mean less noise |
| Gene-to-gene distortion | Some RNAs survive better in blood than others. Higher means a less faithful sample |
| Random seed | The same seed and settings always give the same result |

The page then shows:

- **True map** and **estimated map** of cell death across the tissue.
- **Zone shares**: true and estimated side by side. The lines show a 90% bootstrap
  interval, which covers counting noise only, not the gene-to-gene distortion.
  Below the bars, the **average error** sums this up in one number: the average difference
  between the true and estimated share of the three zones. 0 is a perfect estimate, and about
  67 is the worst possible.
- **How reliable?**: one sample can be lucky or unlucky, so this tab simulates 100 samples for
  each of six liver shares (1% to 50%) and shows the average error of a typical sample and the
  range that 8 out of 10 samples fall in. It uses your cell death, depth and distortion
  settings. Switch on *Run the simulations* to start it; it takes about a second.
- **Plasma profile**: the simulated count for each gene, also available as a table and CSV.
- **Gene map**: where a chosen gene is active in the tissue.

### Things to try

1. Choose *Central*. The estimated map should look very similar to the true one.
2. Lower the liver share to 1% and the depth to 1,000. How wrong does it get? Compare the
   average error under the bars before and after.
3. Raise the distortion to its maximum and change the seed a few times. The answer moves,
   sometimes outside the interval. This is why the interval must not be read as total certainty.
4. Open *How reliable?* and run the simulations with a depth of 1,000, then 30,000. How much
   liver RNA do you need for a typical error below 5 points? Now raise the distortion to its
   maximum: more liver RNA hardly helps any more.

![The How reliable tab](docs/reliability.png)

## How it works

1. **Tissue** (`shedmap/tissue.py`): spots are placed on a grid of hexagonal lobules. Each
   spot gets a position from 0 (central vein) to 1 (portal corner):
   `distance to central / (distance to central + distance to portal)`.
2. **Genes** (`shedmap/genes.py`): each gene has a made-up activity curve along that
   position. Every spot releases the same total amount of RNA when it dies.
3. **Plasma** (`shedmap/plasma.py`): the RNA of all spots is added up, weighted by their
   cell death, and mixed with the blood background. Each gene is multiplied by a random
   distortion factor, then random counts are drawn (multinomial sampling).
4. **Estimate** (`shedmap/estimate.py`): the sample is explained as a mixture of four
   known profiles (central, mid, portal, blood). The mixing proportions are found by
   maximum likelihood, using the EM algorithm.
5. **From RNA to cell death**: the zones contain different numbers of spots, so each
   zone's RNA is divided by its number of spots. The three results are scaled to sum to 100%.
6. **Reliability** (`shedmap/reliability.py`): steps 3 to 5 are repeated for many random samples,
   and each result is compared with the true pattern.

The app reports the **relative** pattern (which zone is dying most), not the absolute
number of dying cells.

### Limitations

- The estimate uses the same gene profiles that made the simulated sample. With real
  data the reference is never perfect, so real results would be worse.
- Only liver and blood cells are included, no other organs.
- Within a zone, cell death is assumed to be even.

## Project structure

```
app.py               the web page
shedmap/             the calculations and plots, usable without the web page
tests/               automatic tests
docs/                pictures used in this README
```

The calculations can also be used directly from Python:

```python
import numpy as np
from shedmap import Tissue, estimate, simulate_plasma

tissue = Tissue()
counts = simulate_plasma(tissue, death=[80, 20, 5], liver_share=0.1,
                         depth=50_000, distortion=0.1, rng=np.random.default_rng(1))
result = estimate(tissue, counts)
print(result.zone_share)     # central, mid, portal
print(result.liver_share)
```

## Run the tests

```bash
pytest
```

## Common questions

**Do I need any data or biology knowledge to try it?** No. Start the app and move the sliders.

**Can I upload my own cfRNA data?** No. The gene profiles are invented, so results on real
data would be meaningless.

**Why is there no estimate when all sliders are 0?** No cells are dying, so there is no
liver RNA to analyse. The app shows a message instead.

**Port 8501 is busy.** Run `streamlit run app.py --server.port 8502`.

## Use of AI

The idea was chosen from options suggested by an AI assistant (Claude). It then helped me to write this
README, and generated the code and tests based on it.

## About

Written by Delfina Papinutti as part of the
[WIS Programming in Python using AI](https://github.com/Code-Maven/wis-python-course-2026-10)
course at the Weizmann Institute of Science.
