# The edge: what is one second of peak torque worth in grams?

## The question

A peak torque is quoted without its seconds. How much lighter can a whole knee be if it only has to hold its 140 N·m for one second instead of ten, and at what hold time does the thing that stops it change from iron and magnet, to copper, to skin?

We went looking for an answer and found none for a whole geared joint (what was searched, and what could not be read, is below). It includes the older question we started from:

### The question underneath: which lever moves the limit?

Inside 80 mm x 70 mm, at 140 N·m, what stops a knee actuator from being lighter: heat, magnetism, or metal that only carries load? And if somebody gives you one improvement, better cooling, better steel in the motor, a stronger magnet or a stronger gear, how many grams does each one buy?

People argue about this from single designs. A map of every design in one envelope can answer it, because the lightest design is allowed to change when the lever moves.

## How it will be run

Take the full search map (`analysis/search/`). For each lever, change that one input, recompute every design, find the lightest one that still meets the same demands, and report grams saved against the baseline lightest design. Two demands are priced apart, because the answer may flip:

- **Demand A, the brochure:** 140 N·m for 2 s from walking-warm copper, no gear overload, 20 rad/s no load. Nothing about how long the robot works.
- **Demand B, the shift:** demand A, and also two hours of walking with a squat with 20 kg every minute in 25 C air, copper never over 120 C.

Levers: heat out of the housing doubled; copper-to-housing resistance halved; stator steel from NO20 to 49 % cobalt iron; magnet remanence up 10 %; copper fill from 0.50 to 0.60; gear allowable stress up 20 %; board, cables, screws and housing plates 20 % lighter (dead metal).

For the seconds: for each hold time of 0.5, 1, 2, 5, 10, 20, 60 and 300 s take the lightest design in the map that holds 140 N·m for that long, starting from its own walking temperature and ending when the copper reaches 140 C.

## The predictions

### First set: the seconds

Written 2026-12-24T02:16Z, before the search existed (`analysis/history/seconds_for_grams.py` is the hand sketch behind it, with its assumptions in it).

- S1. Between 2 and 20 s the least mass rises as t^0.2, plus or minus 0.05, about 1.6 times per decade. A design quoted at 1 s can look roughly 45 % better per kilogram than the same engineering quoted at 10 s.
- S2. Below about 2 s the curve goes flat: going from 2 s to 1 s saves less than 3 %, because teeth and magnets give out before the copper does.
- S3. At 2 s, 10 % better cooling saves less than a quarter of the grams that 10 % more magnet remanence saves. Cooling overtakes gear strength only beyond about 30 s.
- S4. The 100 lightest designs at 1 s and at 60 s share fewer than 10 members.

### Second set: the levers

Written 2026-12-24T01:54Z, before any search code existed. Nothing below has been edited since; corrections go under "What came out".

1. Under demand A the lightest design is limited by metal that carries the output torque and by dead metal, not by heat or magnetism. Output stage, output bearing, housing, board and fasteners will be more than 60 % of the lightest design's mass.
2. Under demand A, doubling the heat out of the housing saves less than 5 g. A 2 to 3 second peak is over before heat reaches the housing.
3. Under demand A, 10 % more magnet saves 8 to 20 g, cobalt iron 5 to 20 g, 0.60 fill 5 to 15 g, 20 % stronger gears 25 to 50 g, 20 % lighter dead metal 50 to 70 g. Order: dead metal, gears, magnet, cobalt, fill, cooling.
4. Under demand B the order changes: cooling and fill climb above the magnet and the steel, and the lightest design gains 40 to 120 g of motor over demand A's.
5. The lightest design sits at a total ratio of 28 to 40, higher than the G1's 22.5, and what stops the ratio going higher is the size of the first sun and the reflected inertia in a fall, not speed.

If prediction 1 is wrong and copper heating or saturation carries more than half of the marginal grams, the usual advice (chase kM) is right and we are wrong.

## Who may have answered this already

The search and its log are in `analysis/history/question-search.md`. In short, as of 2026-12-24T02:25Z:

- Bocchese, Nøland, Bianchi and others (ICEM 2020) give a torque per kilogram ceiling with sensitivities for a bare, surface-cooled motor. We read the abstract only. It mentions no gear, no housing and no hold time.
- Scaling laws from Brussels (Saerens, Crispel) and from MIT and Michigan have no hold time in them.
- Nottingham (Arumugam 2017, Sciascera 2017) designed short-duty motors, each for its own duty.
- Quasi-direct drive against high ratio is largely answered: Shu and others (DLR and ETH, 2026) find no universal ratio limit, with a soft boundary where the reflected motor inertia is about 1.18 times the link's.

- The torque of ONE built actuator against hold time is published. Urs and others (Michigan, 2022, arXiv 2202.12395, table 2): 19.1 N·m for 2 s, 7.5 N·m for 20 s, 4.4 N·m continuous, 482 g, from their thermal model. RAIPAL (Kim, Hwangbo and others, 2026, arXiv 2611.04334, table II): 180 N·m for 26 s and 56 N·m for 30 min at 1.50 kg.
- Nearest neighbour: Huang, Dong and Zhao (September 2026, arXiv 2609.22795) search motor and gear together over many candidates, for rated torque per kilogram and a jump. We found no hold time in it by searching the text and have not read it end to end.

We found nobody who redesigns the whole geared joint for each hold time and gives its least mass. Paywalled full texts were not read, and 13 web queries were refused by the search service. So we say "we found no earlier answer", not "new".

## What came out

`python analysis/edge/run.py` (about ten minutes) on 2,100 solved cross-sections, every stack length, ratio and tooth count redrawn for each hold time; 64 cross-sections kept for the levers. Only machines the drawing program can close are counted. Everything here is computed by our own models, whose mass came out 9 % light on the one real knee we could weigh (`analysis/mass/g1.py`), so read the differences and not the last gram. `python analysis/edge/check.py` works three points again.

| holds 140 N·m dead still for | least mass, g | N·m/kg | motor, g | gears, g | the rest, g | ratio | slots / poles | lobes |
|---|---|---|---|---|---|---|---|---|
| 0.5 s | 649 | 216 | 159 | 262 | 227 | 28.3 | 36 / 40 Halbach | 4 |
| 1 s | 649 | 216 | 159 | 262 | 227 | 28.3 | 36 / 40 Halbach | 4 |
| 2 s | 655 | 214 | 187 | 236 | 232 | 25.2 | 36 / 40 Halbach | 4 |
| 5 s | 701 | 200 | 227 | 236 | 238 | 25.2 | 36 / 40 Halbach | 4 |
| 10 s | 737 | 190 | 193 | 283 | 261 | 31.7 | 36 / 34 Halbach, cobalt | 2 |
| 20 s | 771 | 182 | 221 | 283 | 267 | 31.7 | 36 / 34 Halbach, cobalt | 2 |
| 60 s | 829 | 169 | 316 | 262 | 251 | 28.3 | 36 / 40 Halbach | 4 |
| 300 s | 1030 | 136 | 442 | 250 | 337 | 25.1 | 36 / 40 Halbach, cobalt | 4 |

Two lobes means the stator is pulled into an oval, which hums; we ruled that out for the machine we drew. That machine is also held to a 0.40 mm gap, three planets, plain magnets and wire a shop has in stock, and on the same basis it weighs about 40 g more than this line. That is what those demands cost.

**In one sentence:** the second is cheap. Going from 2 to 20 seconds costs 116 g, 18 %, because at every hold time gears and metal that never gets hot are 62 to 75 % of the knee.

Grams one improvement saves, the lightest machine chosen again each time:

(More copper reads as 0 below 2 s: there the slot is better left emptier.)

| what gets better | 1 s | 2 s | 5 s | 10 s | 60 s | 2 s and the two hour shift |
|---|---|---|---|---|---|---|
| magnet 10 % stronger | 26 | 11 | 12 | 12 | 15 | 0 |
| cobalt iron sheet | 22 | 19 | 20 | 20 | 23 | 2 |
| copper fill 0.45 to 0.54 | 0 | 0 | 10 | 13 | 17 | 0 |
| teeth 20 % stronger | 34 | 27 | 32 | 34 | 35 | 8 |
| teeth 10 % stronger | 19 | 11 | 15 | 18 | 18 | 10 |
| housing, board, bearings 20 % lighter | 46 | 46 | 48 | 52 | 48 | 46 |
| winding to housing 10 % better | 0 | 0 | 2 | 3 | 7 | 0 |
| winding to housing twice as good | 0 | 0 | 15 | 23 | 33 | 0 |
| housing to air and leg twice as good | 0 | 0 | 5 | 6 | 9 | 0 |

### The predictions, one by one

- S1, slope 0.2 give or take 0.05, and 45 % better per kilogram at 1 s than at 10 s: **Wrong.** The slope is 0.07 and the advantage 14 %. Our hand sketch let the whole machine grow with the copper; only the motor does.
- S2, from 2 s to 1 s saves less than 3 %: **Right.** It saves 6 g, 0.9 %. From 1 s to half a second saves 0 g: there the curve does go flat.
- S3, at 2 s 10 % better cooling saves less than a quarter of what 10 % more magnet saves: **Right.** 0.0 g against 11.2 g. Its second half, cooling overtakes tooth strength beyond about 30 s: **Wrong.** It never does, up to five minutes.
- S4, the 100 lightest at 1 s and at 60 s share fewer than 10: **Right.** They share 0.
- 1, gears and dead metal more than 60 % of the lightest 2 s knee: **Right.** 71 %, with the first gear stage counted in, which our sentence did not say.
- 2, twice the heat out of the housing saves less than 5 g at 2 s: **Right.** 0.0 g. Twice as good a path from winding to housing is another matter: 0 g at 2 s and 33 g at 60 s.
- 3, five ranges at 2 s: **Wrong.** magnet 11 g (in 8 to 20); cobalt sheet 19 g (in 5 to 20); copper fill -2 g (under 5 to 15); teeth 27 g (in 25 to 50); dead metal 46 g (under 50 to 70). Order found: dead metal, teeth, cobalt sheet, magnet, winding to housing, housing to air, copper fill. Copper fill was tried from 0.45 to 0.54, not 0.50 to 0.60 as written: 0.45 turned out to be the honest start.
- 4, with the two hour shift, cooling and fill climb above magnet and steel, and the motor gains 40 to 120 g: **Wrong.** The lightest knee that also does the shift weighs 0 g more and its motor +0 g: it is the same machine, which can already do the shift. Order found: dead metal, teeth, cobalt sheet, magnet, winding to housing, housing to air, copper fill.
- 5, the lightest sits between 28 and 40 to 1: **Wrong.** 25.2 at 2 s; 31.7 at 10 s.

### What it means

The brochure trick is smaller than the trade believes and it hides somewhere else. Quoting one second in place of ten gains a designer 14 % per kilogram. Leaving out the housing, the output bearing and the board gains 55 %. So ask first what was on the scale, and then for how long.

What would settle it: one motor of this family wound at two stack lengths, held at the peak against a locked arm with a thermocouple in the hottest slot. That checks the slope. Nobody has done it here; nothing in this file was measured.
