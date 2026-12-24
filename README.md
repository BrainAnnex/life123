# Life123
#### An Open-Source Platform for Quantitative Modeling of Biological Systems

#### [Life123.science](https://life123.science/)

Life123 is a Python-based platform for the **dynamical simulation** of biological systems, with an initial focus on quantitative modeling of biochemical reaction networks.

It brings together:
* reaction kinetics
* diffusion
* spatial compartments and membrane transport
* deterministic and stochastic processes
* simulations ranging from well-mixed single compartments 
to spatially resolved systems in **1D, 2D and 3D** (hence the name!)

Life123 focuses on the *system-level* consequences of biochemical interactions: 
given a biological model and its kinetic and transport parameters, **how does the system evolve over time and space?**

Its long-term ambition is to provide **a foundation for increasingly realistic whole-cell modeling**, as
well as a user-friendly platform to explore biochemical circuits, quantitative interactomics, and systems-biology motifs.

The project left the Beta phase in late 2024, and as of Dec. 2026 it's in its **final Release Candidate** stage (RC9).

![Life123-architecture.png](docs%2FLife123-architecture.png)

# Long-term vision

Life123 is being developed with an ambitious longer-term objective: **increasingly detailed quantitative simulations of biological cells**, 
initially focusing on minimal prokaryotic systems.

The broader vision is to provide a **flexible computational framework for exploring complex biological behavior**, integrating biochemical reactions, spatial organization, transport and other interacting processes.

The platform is designed to evolve as computational capabilities and biological knowledge advance,
and to be **extremely modular**, to "plug in" coarser or finer models.

**CONFERENCES:** Work-in-progress on Life123, and long-term aspirations, have been presented at several conference.   
[Writeup based on talks given at past conferences](https://julianspolymathexplorations.blogspot.com/2025/09/quantitative-reactomics-open-source-platform.html)


![Life123-modularity.png](docs%2FLife123-modularity.png)


---

# Explore the "In-Silico Experiments"
Life123 comes with a growing collection of Jupyter notebooks, 
called experiments, demonstrating the construction, execution, visualization and analysis of biochemical and biological simulations.

They cover a range of topics, from basic biochemical reactions and enzyme kinetics to diffusion, spatial reaction networks, 
thermodynamically-consistent random reaction networks, macromolecules and membrane-related phenomena.

The experiments are designed to be explored, modified and extended. They also provide a practical **introduction/tutorials** to the software and its capabilities.

### [Explore the Experiments](https://life123.science/experiments)


![macromolecules_1.png](docs%2Fmacromolecules_1.png)



---

# Try Life123 - no install required!
**TRY OUT THE LIVE DEMO** (no installation nor registration!)  
```diff
# Hosted JupyterLab environment
# Binder sessions are temporary. Download any notebooks or other work you wish to preserve.
```
Click on
[![Binder](https://mybinder.org/badge_logo.svg)](https://mybinder.org/v2/gh/BrainAnnex/life123/main)  

1. Launch the environment using the "launch binder" button.
2. Say *CANCEL* when asked to include "jupyterlab-dash" in the build.
2. Open the `experiments` folder.
3. Choose a notebook, inspect its contents, run it, modify it and experiment as you please.

Note that several notebooks create **HTML files**, by the same base name as the notebook.


"Binder", the host of the live demo, is akin to Google's Colab:
short-term runs on a hosted JupyterLab environment.  
It takes ~1 min. to launch... and then you'll have your own private copy of all the notebooks,
ready to view, or *change and re-run, if you wish.* 

Make sure to download any change you want to preserve: nothing gets saved on Binder!

(Note: if you want to simply VIEW the notebooks rather than run them, 
you may simply follow the links in the [Experiments Page](https://life123.science/experiments) )

---


## How to Use
See this [3-min video](https://www.youtube.com/watch?v=FOhQgPZaEsA)

## How to Run Locally
`pip install life123`

For details, see the [Life123 Download/Install page](https://life123.science/install)

---

# Explore Life123

- Getting started: [Overview](https://life123.science/), [QUICK-START](https://life123.science/one_click_live_demo), [Download/Install](https://life123.science/install)
- Learn through experiments: [Annotated Jupyter notebooks and simulation examples](https://life123.science/experiments)
- Technical background: [User Guide](https://life123.science/guide)
- Project: [Technology](https://life123.science/technology), [History](https://life123.science/history), [About](https://life123.science/about), [Participate](https://life123.science/participate)
- [Follow our blog/discussions](https://github.com/BrainAnnex/life123/discussions)
---


## Interested in contributing?
Life123 is an evolving open-source project, and contributions are welcome.

Whether your interests lie in biological modeling, biochemical kinetics, numerical methods, 
Python development or visualization, there are opportunities to help extend the platform.

See the [GitHub Discussions](https://github.com/BrainAnnex/life123/discussions) or open an issue to get involved.
