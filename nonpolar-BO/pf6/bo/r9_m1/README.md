# r9_m1

Parameters: charge scale 0.83, Li-O EC 2.137 A, Li-O DMC 2.133 A, Li-F 2.21 A, anion-solvent scale 0.945

Hand-chosen (round 9). Basis: r7_p8 (theta 0.54) met every target except pairing (0.09 anions/Li vs window 0.15-0.5).
Pairing rises steeply with charge scale: 0.09 at 0.76 (r7_p8), 0.16 at 0.83 (r8_probe), 0.86 at 0.946 (r7_p2).
f_EC is very sensitive to the Li-O size gap: DMC larger than EC pushes DMC out of the shell (r8_p1/p3/probe), and
f_EC also rises with charge scale, so Li-O(DMC) is kept <= Li-O(EC). The anion-solvent scale is set to hold density
(about +0.0065 per +0.03 in charge scale, interpolated from r7_p8 and r8_probe). Li-F 2.21 A (r7_p8) throughout.

This point: corrected r8_probe: same charge, now with r7_p8's Li-O(DMC) 2.133 A (r8_probe used 2.15 by mistake). Expect pairing ~0.16 with f_EC back near target.
