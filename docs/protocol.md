# Corrected protocol for semiempirical pocket–ligand interaction labels

Step-by-step specification of the procedure implemented in
`scripts/build_qm_pocket_labels.py`. Written so that it can be followed with any
equivalent toolchain, not only the one used here.

---

## 0. What goes wrong without it

A pocket–ligand interaction label is defined as

    E_int = E(complex) − E(pocket) − E(ligand)

Assembled from the output of a standard docking run, each of the three terms can
be computed on a species that does not exist:

* AutoDock Vina writes PDBQT, which carries only polar hydrogens. A ligand read
  back from a docked pose therefore retains roughly a tenth of its hydrogens.
* A pocket cut from a deposited crystal structure has no hydrogens at all, and
  every bond severed at the cutoff boundary is left as an open valence.
* `xtb` assumes a net charge of zero unless given `--chrg` or a `.CHRG` file. A
  pocket containing two Zn(II) ions, several aspartates and a thiolate is then
  computed as a neutral closed-shell species.

None of these produces an error or a warning. The SCF converges. The resulting
energy has a plausible sign. The failure is silent, and it is largest exactly
where the chemistry is most interesting — at the metal.

---

## 1. Receptor preparation

**1.1 Resolve alternate locations.** Retain altloc blank or `A`. Blank the
altloc column before passing the file onward; some tools abort on mixed
occupancies rather than choosing.

**1.2 Remove backbone-incomplete residues.** A residue lacking N, CA or C cannot
be capped or reconstructed. Drop it. In 4BZ3 this is the C-terminal Ser263.

**1.3 Protonate at the working pH without moving heavy atoms.**

```
pdb2pqr --ff=AMBER --with-ph=7.4 --titration-state-method=propka \
        --keep-chain --nodebump --noopt --pdb-output=out.pdb in.pdb out.pqr
```

`--nodebump` and `--noopt` are not optional. Run with defaults, PDB2PQR's
debumping and hydrogen-bond optimisation displace side-chain heavy atoms — in
the two structures used here, 111 and 47 atoms respectively moved by more than
0.5 Å, with maxima near 6 Å. Docked poses were generated against the
undisplaced coordinates, so any displacement introduces artificial overlap.
Verify afterwards that the maximum heavy-atom displacement is 0.000 Å.

**1.4 Do not reconstruct unobserved side chains.** PDB2PQR will rebuild side
chains that have no density in the deposited model, and places them by ideal
geometry. If the docking receptor was prepared without those atoms — as it will
have been — the rebuilt side chain can occupy the volume the ligand was docked
into. Truncate the residue at its last observed atom and cap with hydrogen
along the severed bond vector instead.

In 4BZ3, Phe62 has no side-chain density. Reconstructing it produces heavy-atom
overlaps with docked ligands down to 0.32 Å in 12 of 90 systems. Truncating it
removes every overlap.

**1.5 Select catalytic metals only.** Retain a metal ion where at least two
protein donor atoms (N, O or S of His, Asp, Glu, Cys) lie within 2.8 Å. Discard
surface and crystallisation-buffer metals. Chain A of 4BZ3 carries a third zinc
ligated by His153 alone; it is not part of the catalytic site.

**1.6 Correct the metal-site chemistry that the protonation tool cannot know.**
PDB2PQR has no knowledge of the metal, so two assignments must be imposed:

* A cysteine whose SG lies within 2.8 Å of the metal is a **thiolate**: remove
  the SG hydrogen and set the residue charge to −1. (NDM-1 Cys208, VIM-2 Cys198.)
* A histidine coordinating through ND1 or NE2 must be **deprotonated at the
  coordinating nitrogen**. Where the tool has placed the hydrogen there, move it
  to the other ring nitrogen. (NDM-1 His122, VIM-2 His114 and His116.)

---

## 2. Ligand preparation

**2.1 Take the heavy-atom geometry from the docked pose**, unchanged.

**2.2 Restore hydrogens** at the working pH:

```
obabel -ipdbqt pose.pdbqt -oxyz -h
```

**2.3 Verify the hydrogen count** against the count required by the molecule's
reference SMILES. This is the single cheapest guard against the whole failure
mode, and it is a strict equality test, not a tolerance. In this work it
succeeded for 45 of 45 molecules on first pass; the naive route supplied a
median of 2 hydrogens where 16 were required.

**2.4 Set the ligand's formal charge** from the reference structure rather than
assuming neutrality.

---

## 3. Pocket definition

**3.1 Select whole residues**, not individual atoms, where any heavy atom lies
within the cutoff (6.0 Å here) of any ligand heavy atom. Atom-wise selection
severs side chains mid-bond and makes per-residue charge assignment impossible.

**3.2 Cap backbone breaks.** Where a selected residue's sequence neighbour is
absent, place a hydrogen along the severed N–C bond vector at 1.01 Å (amide N)
or 1.09 Å (carbonyl C).

**3.3 Compute the net charge explicitly.** Sum the per-residue formal charges —
conveniently obtained by summing the PQR partial charges per residue, which are
integral — and add +2 for each retained Zn(II). Caps are neutral. In this work
the resulting pocket charges span 0 to +5; all were computed as 0 by the naive
protocol.

---

## 4. Energies

Run the three single points on **identical coordinates**, each with its own
charge:

```
xtb in.xyz --gfn2 --sp --chrg <Q> --iterations 500
```

with Q(complex) = Q(pocket) + Q(ligand). Record SCF convergence for all three;
`xtb` prints a final energy even where the SCF has not converged, so parsing the
energy alone is not sufficient.

---

## 5. Diagnostics to record with every label

| Diagnostic | Expected | Failure signature |
|---|---|---|
| Pocket hydrogen count | ≈ 1 per heavy atom | 0 |
| Ligand hydrogens vs SMILES | equal | ~10 % of required |
| Assigned pocket charge | integral, often non-zero | 0 everywhere |
| Metal Mulliken charge | +1.0 to +1.4 for Zn(II) | ≈ +0.25 |
| Minimum pocket–ligand heavy-atom distance | > 2.0 Å | < 2.0 Å |
| SCF convergence, all three species | true | — |
| \|E_int\| | tens of kcal/mol | > 100 kcal/mol |

Any one of these, checked once, would have exposed the failure before it reached
a model.

---

## 6. What this protocol does not address

The pocket is a single static truncated model in the gas phase. It carries no
explicit solvent, no conformational ensemble, no entropy and no reorganisation
term, and GFN2-xTB overbinds in the gas phase. These labels are descriptors for
comparison under a fixed protocol, not binding free energies. Ligand ionisation
is taken from the reference structure as deposited rather than enumerated at
pH 7.4; that is a further refinement, and it is the next thing we would change.
