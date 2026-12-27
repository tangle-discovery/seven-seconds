# The search, in short

`python -m knee.search --shard I --of N --round R` solves cross-sections, `compose` builds whole actuators from them, `refine` picks the next round's parents, `finalists` and `candidates` work the leaders again on a finer mesh, `chosen` refreshes the row of the machine we drew. `columns.md` explains every column. `freeze.py` shows how the leading plain section became the machine in `design/knee.json`.

All numbers here are computed or assumed; nothing has been built.

## Next step for somebody who runs the knee fast: cut each magnet in two

Not built into the machine. Each magnet, 5.2 mm wide, becomes two pieces of 2.57 mm with a 0.1 mm glue line (assumed), which costs 1.9 % of the field.

| | whole | cut in two |
|---|---|---|
| iron and magnet heat at 3,000 motor rpm | 17.8 W | 13.2 W |
| of it in the magnets | 6.1 W | 1.5 W |
| iron and magnet heat in the walk | 1.37 W | 1.16 W |
| 140 N·m dead still, lower field code | 4.04 s | 3.81 s |
| housing at 17.5 N·m, 3,000 rpm, 40 C air | 119 C | 111 C |
| torque for ever in that case, the rival's limits | 0 N·m | 2.5 N·m |

3.9 g more stack (15.6 mm) brings the hold back to 4 s. Price by knee/cost.py: about 37 USD a knee at 100, 6 USD at 10,000. The magnet part is a resistance-limited estimate with the magnet's width as the path; it leaves out the ends of the pieces.
