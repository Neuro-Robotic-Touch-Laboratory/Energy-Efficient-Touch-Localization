# Energy-Efficient-Touch-Localization

This repository contains the code used to conduct the experiments detailed in the paper: ["Bioinspired Spiking Architecture Enables Energy-Constrained Touch Encoding"](https://www.nature.com/articles/s41467-026-68858-7) (**Nature Communications, 2026**).
The work introduces a neuromorphic tactile system that integrates artificial skin with spiking hardware to achieve high-accuracy touch encoding at ultra-low power. 
By leveraging bioinspired circuit principles, the proposed architecture supports robust sensing under multitouch and dynamic interaction conditions while significantly reducing energy consumption.


<p align="center"> <img src="imgs/FIG1.png" alt="Representation of the e-skin and of the neuromorphic processing of tactile stimuli." width="900"/> </p>



### Overview
This repo includes code for:
1. simulating Spiking Neural Network (SNN);
2. training SNNs with the learning algorithm presented in the paper;
3. reproducing the results of the experiments described in the paper.

The code for the simulation and training of SNN has been developed in C++ and is structured in such a way that general networks of supported point neurons can be implemented and trained with the adopted training algorithm.
In combination with this code, a Python 3 module has been implemented in order to handle the training process and import and preliminarily analyze the results of the simulations. The related documentation and tutorials are published on readthedocs.org at [this link](https://energy-efficient-touch-localization-doc.readthedocs.io/en/latest).

To reproduce the experimental results from the paper, please refer to the src/build/run_indentation_example.ipynb Notebook. **Note:** Running this notebook requires compiling the C++ library for SNN simulation and training. For compilation instructions, see the [setup](https://energy-efficient-touch-localization-doc.readthedocs.io/en/latest/setup.html) section in the documentation.

Useful Data to reproduce the figures of the paper are reported in src/data_figs.

### Key Results

Our bioinspired spiking neural networks achieve super-resolution touch
localization on an optical-fiber electronic skin, combining high spatial
accuracy with ultra-low-power neuromorphic inference.

| Metric | Result |
|:---|:---|
| Median localization error | **3.05 ± 0.13 mm** (SF-DIR) |
| Error reduction | **32%** vs. deep learning baseline (4.49 ± 0.15 mm) |
| Spatial super-resolution | Up to **10×** |
| Inference power | **185 µW** |
| Resting power | **8.7 µW** |
| Hardware deployment | DYNAP-SE mixed-signal neuromorphic processor |
| Generalization | Unseen multi-touch and dynamic stimuli |

Power measurements refer to the neuromorphic processor.
The networks generalize to complex tactile stimuli despite being
trained on single-point indentations.

See the [paper](https://www.nature.com/articles/s41467-026-68858-7)
for detailed experimental results and hardware characterization.

### Cite
If you find the code in this repository useful, please cite:

```bibtex
@article{ortone2026bioinspired,
  title={Bioinspired spiking architecture enables energy constrained touch encoding},
  author={Ortone, Andrea and Filosa, Mariangela and Indiveri, Giacomo and Desoli, Giuseppe and Mazzoni, Alberto and Oddo, Calogero Maria},
  journal={Nature Communications},
  year={2026},
  publisher={Nature Publishing Group UK London}
}