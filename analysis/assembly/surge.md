# A braking knee with no battery: how high does the rail go?

Too high for the clamp on the board. The cure is a trip and not a bigger clamp. Nothing here was built. Numbers: `surge.json`, from `surge.py`.

**The clamp.** SMBJ58A opens between 64.4 and 71.2 V and lets 93.6 V stand at 6.4 A ([sheet](https://www.vishay.com/docs/88392/smbj.pdf), page 2). On a straight line between those points it keeps the rail under 80 V only up to 2.5 A. The bridge switches, the brake switches and the gate driver's supply pin all end at 80 V.

**What the knee pushes back** if the lead comes off while it brakes, at most:

| knee speed | power back | clamp takes | rail with a hard clamp |
|---|---|---|---|
| 2 rad/s | 62 W | 0.8 A | 74.1 V |
| 4 rad/s | 243 W | 3.0 A | 81.6 V |
| 8 rad/s | 833 W | 8.3 A | 100.3 V |
| 12 rad/s | 1460 W | 12.6 A | 115.5 V |
| 20 rad/s | 2715 W | 19.5 A | 139.4 V |

A fall lasts tenths of a second. The clamp is good for 600 W during a thousandth. It would die, and the switches with it.

**Opening every switch does not help.** The current in the winding then runs through the diodes into the rail: from 48 V to 107.3 V without a clamp at the peak current, 100.3 V with one, 113.0 V from a full battery's 54.6 V. The rail holds only 66 uF at 48 V, not the 250 on the label.

**The cure: close the three low switches at 64 V.** The current then goes round inside the motor and the rail gets nothing. A comparator inside the processor does it without the program; three resistors on the board bring the rail down to its level (`bus_divider` in `dense/sub/board.py`). With 3 us for everything and 2 % of error the rail ends at 69 V, 74 V with old hot capacitors. It would take 4 us to reach 80. No grams and no money: the processor has four comparators inside (ST sheet DS12589, page 1) and its timer a break input. That the break can hold the low switches closed is from memory of ST's manual, which is not on file: step B1 of `build.json` tests it. It cannot be lower: a full battery is 54.6 V and the ripple at the peak adds 6 V.

**Two orders the wiring must keep**
1. First the low switches, then ENABLE. The three brake switches need 4.7 ms to close; the driver may let go at once. In that gap the joined current, 101 A at 8 rad/s, would go into the rail and lift it from 48 to 125.7 V. So the brake line rises first, on a pin of its own, and ENABLE falls 5 ms later.
2. If the processor dies, its pins float. Run the driver with three inputs and pull the three INL pins up: floating then means low switches closed, not all open.

**What the magnets feel.** Closing the low switches in full braking gives a first swing of about 160 A at 8 rad/s and 220 A at 20 rad/s, with the inductance held constant, which overstates it. Magnets at 120 C are spared up to 127 A; at 161 A nothing is lost at 80 or 100 C and 2.8 % at 120 C (`../history/dead_knee.json`). 220 A has not been checked.

**What 100 V switches would cost.** ISC022N10NM6 is the 100 V part of the same size: 2.24 mOhm against 1.64, 3.6 W more in a leg at 90 A, about 8 K warmer after 10 s. Alone it cures nothing, because the driver's supply pin ends at 80 V as well. Not taken.

**Also found.** At the peak the rail ripples by 10.0 V from top to bottom, not the 2.2 V the label promises, and with a metre of cable (1 uH, assumed) the capacitors ring at 20 kHz, on top of the 20 kHz of the bridge. Plugged into a live lead the empty capacitors swing to 142 V. The battery must start softly.

**The clamp stays** for the short spikes of the cable. It is not what guards the switches.

**To settle it:** the board on a bench supply with a diode in the lead, the motor driven by another one, brake, and watch the rail with a scope.
