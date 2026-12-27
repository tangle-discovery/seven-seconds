# One over d: the noisy class of 1931

Source: Quentin Graham, Sterling Beckwith and Frank H. Milliken (Westinghouse), "Magnetic Noise in Synchronous Machines", Transactions of the AIEE, vol. 50 no. 3, September 1931, pp. 1056-1062.
Scan: https://archive.org/details/transactions-american-institute-of-electrical-engineers_1931-09_50_3

p. 1060:
> "experience indicates that it is usually the machines having Case 1 distribution that produce troublesome noise. Thus machines having a number of slots per pole consisting of an integer plus a fraction having numerator equal to one or minus one are most likely to be noisy."

(The scan's text layer reads "aie" for "one" in the last sentence; the page defines Case 1 as n = +1 or -1.)

p. 1060, a stator caught ringing:
> "The number of slots per pole was such as to give a vibrating frequency of 635 cycles while the calculated resonant frequency of the frame for this mode of vibration was 645 cycles."

p. 1060, on the same machine:
> "One machine exhibiting this type of vibration had eight distinct nodes (the four-pole type of pull)."

Eight nodes are four lobes, the same as our 24 slots and 28 poles.

Our sum: `slot_noise.py` and `slot_noise.json`.
