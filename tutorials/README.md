# SpaMEND notebooks

Choose a title to read the code and saved figures on GitHub. For an interactive copy, select **Colab** and use **Runtime → Run all**. Nothing needs to be uploaded for these examples.

| Start here if you want to… | Example data | Run |
| --- | --- | --- |
| [01 · Predict cortical layers and check the errors](01_mapping.ipynb) | Human prefrontal cortex, two Visium sections | [Colab](https://colab.research.google.com/github/xiaoxiaoxier1026/SpaMEND/blob/main/tutorials/01_mapping.ipynb) |
| [02 · Predict a gene hidden from both panels](02_expression.ipynb) | Oral tumor tissue, two Visium sections | [Colab](https://colab.research.google.com/github/xiaoxiaoxier1026/SpaMEND/blob/main/tutorials/02_expression.ipynb) |
| [03 · Compare label transfer with and without PCA](03_fields.ipynb) | Two simulated imaging fields, 288 cells per section | [Colab](https://colab.research.google.com/github/xiaoxiaoxier1026/SpaMEND/blob/main/tutorials/03_fields.ipynb) |

Each notebook is independent. Run 03 first for a quick installation check. The two Visium notebooks download public counts and positions. They use shorter training runs than the study. Saved figures reflect one run and can differ across devices.

**Using JupyterLab?** Follow the [local setup](../README.md#local-setup). The notebooks save CSV and AnnData files under `outputs/` in your working directory. The scripts in this folder are for [batch processing](../docs/data.md#batch-processing) and are optional.
