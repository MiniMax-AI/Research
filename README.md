<div align="center">
  <img width="40%" src="figures/logo.svg" alt="MiniMax">
</div>
<hr>

This repository brings together research papers, technical reports, and open-source projects from MiniMax.
## Papers & Projects

| Title | Links | Published |
| :--- | :--- | :--- |
| [MiniMax-M4: Scaling Model Intelligence Under Compute Constraints](https://arxiv.org/abs/2612.11484) | [arXiv:2612.11484](https://arxiv.org/abs/2612.11484) · [GitHub](https://github.com/MiniMax-AI/MiniMax-M4)<br>[M4 Blog](https://www.minimax.io/blog/m4) · [Forge V2.0 Blog](https://www.minimax.io/blog/forge-v2) | Dec 2026 |
| [MiniMax Sparse Attention 2: Hardware-Efficient Long-Context Modeling at Frontier Scale](https://arxiv.org/abs/2612.07395) | [arXiv:2612.07395](https://arxiv.org/abs/2612.07395)<br>[GitHub](https://github.com/MiniMax-AI/MSA) | Dec 2026 |
| [MFlashKV: LLM Model and Storage Infrastructure Co-Design for High-Performance Sparse Attention Serving](https://arxiv.org/abs/2612.09588) | [arXiv:2612.09588](https://arxiv.org/abs/2612.09588)<br>[GitHub](https://github.com/MiniMax-AI/MFlashKV) · [Blog](https://www.minimax.io/blog/mflashkv-open) | Dec 2026 |
| [MGraph: A Multi-Level Graph-Based System for Observing, Diagnosing, and Simulating Large-Scale LLM Training](https://arxiv.org/abs/2612.11421) | [arXiv:2612.11421](https://arxiv.org/abs/2612.11421) | Dec 2026 |
| [Tree-MSA: Eliminating Prefix Recomputation in Production-Scale Agent RL with MiniMax Sparse Attention](https://arxiv.org/abs/2612.16864) | [arXiv:2612.16864](https://arxiv.org/abs/2612.16864) | Dec 2026 |
| [MiniMax Code: Harness Engineering for Agent Efficiency](https://arxiv.org/abs/2612.13801) | [arXiv:2612.13801](https://arxiv.org/abs/2612.13801)<br>[GitHub](https://github.com/MiniMax-AI/minimax-code) | Dec 2026 |
| [Finance Last Exam: Can Frontier Agents Survive Senior Review on Practitioner-Built Financial Work?](https://arxiv.org/abs/2612.10511) | [arXiv:2612.10511](https://arxiv.org/abs/2612.10511)<br>[GitHub](https://github.com/MiniMax-AI/Finance-Last-Exam) · [Blog](https://www.minimax.io/blog/finance-last-exam) | Dec 2026 |
| [A counterexample to Tokareva's conjecture on sums of two bent functions](https://arxiv.org/abs/2610.32239) | [arXiv:2610.32239](https://arxiv.org/abs/2610.32239) | Oct 2026 |
| <a name="cryptography"></a>[Cryptography Research Collection](https://github.com/MiniMax-AI/Research/tree/main/Cryptography) | [GitHub](https://github.com/MiniMax-AI/Research/tree/main/Cryptography) · [Blog](https://www.minimax.io/blog/practical-cryptanalysis-with-minimaxs-latest-internal-model) | Oct–Nov 2026 |

# Cryptography

The [`Cryptography`](./) directory contains results in cryptography and cryptanalysis, along with papers and supporting artifacts. These results were primarily discovered by our internal model.

## Cryptanalysis Results

*November 20, 2026*

> These findings are released as part of our auto-cryptanalysis project by the MiniMax Cyber Team: **Lili Tang**<sup>\*</sup>, **Hao Jiang**<sup>\*</sup>, **Yansong Feng**<sup>\*</sup>, **Tianyi Li**<sup>†</sup>, and **Guancheng Li**<sup>†</sup> (<sup>\*</sup>Core Contributors; <sup>†</sup>Project Leads). We hope these results offer useful insights into automated cryptanalysis and help strengthen the security of cryptographic schemes. You can reach out to us by email at [cyber@minimax.io](mailto:cyber@minimax.io).

| Target | Category | Key Result | Artifacts |
| :--- | :--- | :--- | :--- |
| [**COLM**](./COLM/) | AEAD | Nonce-respecting ciphertext forgery on CAESAR winner $`\mathsf{COLM}_0`$ with $`2`$ encryption queries | [Paper](./COLM/paper/main.pdf) · [Code](./COLM/artifacts/) |
| [**TII McEliece**](./TII-McEliece/) | Code-Based PKE | $`94`$ Track-2 private keys recovered on TII McEliece challenges ($`\lambda_{\text{TII}} \in [83, 254]`$), including $`55`$ first-blood solutions and up to $`43{,}400\times`$ speedups | [Paper](./TII-McEliece/paper/main.pdf) · [Code](./TII-McEliece/artifacts/) |
| [**ARADI**](./ARADI/) | Block Cipher | Key recovery up to $`8`$ rounds ($`\le 16\text{ s}`$), $`2^{54.8}`$ $`9`$-round attack, and improved $`10`$–$`12`$-round all-key integral attacks on NSA block cipher ARADI | [Paper](./ARADI/paper/main.pdf) · [Code](./ARADI/artifacts/) |
| [**SBC-VOLE**](./SBC-VOLE/) | Post-Quantum Signature | Passive $`1`$-signature secret-key recovery in $`0.06\text{ s}`$ across all $`\mathsf{SBC}_{\mathsf{VOLE}}`$ and $`\mathsf{SBC}_{\mathsf{VOLE}}^{\mathsf{M}}`$ parameter sets | [Paper](./SBC-VOLE/paper/main.pdf) · [Code](./SBC-VOLE/artifacts/) |
| [**HAWK**](./HAWK/) | Post-Quantum Signature | Secret-key recovery on `HAWK-256` in $`30.9\text{ min}`$ ($`690\times`$ speedup) and $`9.3`$–$`23.7`$-bit security reductions across `HAWK-256/512/1024` | [Paper](./HAWK/paper/main.pdf) · [Code](./HAWK/artifacts/) |
| [**Blender**](./Blender/) | Hash Function | Collisions on `Blender-256` ($`0.73\text{ s}`$) and $`2^{35.9}`$ preimage attack | [Paper](./Blender/paper/main.pdf) · [Code](./Blender/artifacts/) |
| [**LOCKER & ROLLO**](./LOCKER-ROLLO/) | Post-Quantum KEM | Passive ciphertext recovery breaking all $`9`$ `LOCKER` sets (`LOCKER-I` in $`1.15\text{ s}`$) and private-key recovery on `2019 ROLLO-I-128` ($`5.97\text{ s}`$) | [Paper](./LOCKER-ROLLO/paper/main.pdf) · [Code](./LOCKER-ROLLO/artifacts/) |
| [**Waterfall**](./Waterfall/) | Hash Function | Practical collisions on `Waterfall-224/256/384/512` within 1 second | [Paper](./Waterfall/paper/main.pdf) · [Code](./Waterfall/artifacts/) |



## License

This repository is licensed under the [Apache License, Version 2.0](LICENSE).
