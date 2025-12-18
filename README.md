# Chain_of_Unit_Physics

**Chain of Unit-Physics: A Primitive-Centric Approach to Scientific Code Synthesis**

> Chain of Unit-Physics framework is a first-principles (or primitives)-centric, multi-agent system in which human expert knowledge is encoded as unit-physics tests that explicitly constrain code generation. 

## Overview
The following codes calculate ignition delay times for different fuels using **explicit integration schemes** (RK4 or Euler) while only using Cantera for gas properties - NOT for reactor network integration.
A small set of unit-phyiscs tests are included in **unit_physics_v1.json**.

## This repo contains output codes for different LLMs and AI systems.

### 📥 Directory layout
```text
├─ closed-weight models/
│  ├─ chatgpt/
│  ├─ claude_code_reactorExplicit/
│  ├─ claude_sonnet_4.5/
│  ├─ gemini_2.5_pro/
│  └─ openai_codex/
├─ chain_of_unit_physics_output.py
├─ ign_calculator_oss20b_CoT.py
├─ ign_calculator_oss20b_noCoT.py
└─ unit_physics_v1.json
```

## Dependencies

```bash
pip install cantera numpy matplotlib
```

Or with conda:
```bash
conda install -c cantera cantera numpy matplotlib
```

---

## 📬 Contact
**Authors:** 
    - Vansh Sharma and Venkat Raman
    - Email at: vanshs@umich.edu and ramanvr@umich.edu

**Research Group:**
    - [Advanced Propulsion Concepts Lab](https://sites.google.com/umich.edu/apcl/home?authuser=0)  
    - Department of Aerospace Engineering, University of Michigan, Ann Arbor

---


##  ⚖️ License

Shield: [![CC BY-NC 4.0][cc-by-nc-shield]][cc-by-nc]

This work is licensed under a
[Creative Commons Attribution-NonCommercial 4.0 International License][cc-by-nc].

[![CC BY-NC 4.0][cc-by-nc-image]][cc-by-nc]

[cc-by-nc]: https://creativecommons.org/licenses/by-nc/4.0/
[cc-by-nc-image]: https://licensebuttons.net/l/by-nc/4.0/88x31.png
[cc-by-nc-shield]: https://img.shields.io/badge/License-CC%20BY--NC%204.0-lightgrey.svg
