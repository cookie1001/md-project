# Testing new term for BO

Using the LJ scalings of best-so-far, r2p8, we see if we can resolve the fact that thus far density demands high charge scaling but will not be good for MSD.

# test A
python $S/render_params.py --salt pf6 --data data.lmp --in-lmp pair.lmp --config ../bo_config.json \
  --q-scale 0.75 --sigma-li-oec 2.165 --sigma-li-odmc 2.161 --sigma-li-fp 2.388
python $S/anion_solvent_scale.py --data data.lmp --in-lmp pair.lmp --scale 0.95
# test B: same, with --scale 0.90


# test C: r2p8 with 0.75 CHARGE scale, no LJ anion scaling.

This one is a valid test under current BO and is a comparison. We change to 0.75 because we know this is supposedly whats best for ion dynamics. We are trying to resolve whether
an additional parameter can resolve the conflict.