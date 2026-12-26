# PC-90446 · Four outcomes of rank two

[Proof (three pages)](submission/proof.pdf) · [Source](submission/proof.md) · [Checks](check_output.txt) · [Research log](log.md) · [AI activity](trajectory.md)

We prove that four rank-two projective measurements, each with four outcomes, cannot be algebraically fourfold unbiased on an eight-dimensional complex space. All measurements can vary. Larger parameters remain open. The proof is analytic and independent of the software.

## Reproduce the checks

From this directory run

```sh
python3 submission/algebra.py
python3 submission/matrices.py
python3 submission/branches.py
```

Tested with Python 3.12.3, SymPy 1.14.0 and NumPy 2.5.5. The algebra script checks quaternion identities and eliminates the coplanar parameters. The matrix script independently checks finite examples by integer arithmetic. The last script uses explicit complex matrices over radicals to test local configurations in both geometric cases. Each script includes negative controls. These tests are supplementary and have no status as an official checker.

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions as solvers. OpenAI Codex (gpt-6.3-astra high) assisted research, proof development, writing and verification.
