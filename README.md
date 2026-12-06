
<h1 align="center"> Causal Inference & Machine Learning  </h1>
<p align="center">
   
   > 👩🏻‍💻 *Project by Lucia Sauer*  
   > 🎓 *Master in Data Science – Barcelona School of Economics*

</p>

<p align="center">
 <img src="https://img.shields.io/badge/Python-3.11-blue?logo=python" alt="Python" /> 
 <img src="https://img.shields.io/badge/Stata-17-darkgreen?logo=stata" alt="Stata" /> 
 <img src="https://img.shields.io/badge/UV-Tool-purple?logo=uv" alt="UV" />  
</p>




Welcome to the repository for the **Teaching Assistant (TA) sessions** of *Causal Inference & ML*, which contains materials for the **2 sessions** designed as a *practical companion* to the lectures by **Prof. Laura Mayoral**.

-----
## 🗂️ Repository Structure

Each TA session has its own folder with the same structure:

```
TA1/                            Session 1 · Panel data: static and dynamic linear models
├── TA1.do                      Stata code for the session
├── TA1.ipynb                   Same code in Python (Jupyter notebook)
├── data/                       Datasets used in the session
└── slides/
    ├── TA1_slides.html         Slides (open in any browser)
    ├── TA1_slides.pdf          Slides (PDF)
    ├── TA1_slides.qmd          Quarto source of the slides
    ├── _quarto.yml             Quarto settings to render the slides
    └── figures/                Images used in the slides

TA2/                            Session 2 · Nonlinear panels, nonparametric and semiparametric regression
├── TA2.do
├── TA2.ipynb
├── data/
└── slides/                     (same structure as TA1)

theme/                          Shared style of the slides (you do not need to open it)
```

Run the code from the session folder (e.g. `cd TA1`), so that the paths to `data/` work:

- **Stata:** `cd "<path to the repo>/TA1"` and then `do TA1.do`
- **Python:** open `TA1.ipynb` with the environment created by `uv sync` (see below).

---


## 🛠️ Software & Tools

We’ll be working with:

- **Stata** 
- **Python (pandas, statsmodels, linearmodels, matplotlib)**  

> 💡 **Tip:** Choose whichever language you feel most comfortable with. Parallel examples will be provided when possible.

---

## ✨ How to Use This Repo

1. Clone or download the repository:
   ```bash
   git clone https://github.com/luciasauer/bse_causal_inference_ml.git
   ```

2. Make sure you have [uv](https://docs.astral.sh/uv/) installed in your computer and sync the environment by running:
   ```bash
   uv sync
   ```

   This will install all the required dependencies in your environment. Then, activate the environment:
   ```bash
   source .venv/bin/activate
   ```


