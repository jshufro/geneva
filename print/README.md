# Hand-cranked Geneva model (US 3,597,918)

One turn of the crank advances the numbered wheel one station (of five).

## Print
One of each file in `stl/`, already oriented. No supports. 0.2 mm layers, 3 walls, 20% infill
(100% for `handle_spindle` and `crank_arm`). Largest part: 156 x 149 mm.

## Hardware
5x M3x16 screws. They cut their own threads: go slowly, stop when snug.

## Assemble
1. Slide `stand_plate` into `stand_base`, posts facing the lettering. Two screws from the back.
2. Put `driver_disc` on the thick post and `wheel_polygon` (pegs up) on the thin post, with one curved
   edge of the polygon seated against the round part of the disc and the disc's relief facing away.
3. Press `wheel_star` onto the pegs, numbers up.
4. Push `handle_spindle` through the crank from the pin side, add the knob, `cap_handle` and a screw.
5. Fit the crank on the D-shaped hub, pin toward the plate. It only goes on one way.
6. Add `cap_driver` and `cap_wheel` with screws. Both parts should spin freely.

A little dry PTFE or silicone lubricant helps. If it binds, raise `CLR`, `BORE` or `KEY` in `build.py` and rerun it.
