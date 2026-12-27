# Turn the end plate one bolt hole

Source: Damon D. Phinney, Ball Aerospace, "Anatomy of a Bearing Torque Problem", NASA aerospace mechanisms symposium, 1987, pp. 315-323.
Scan: https://ntrs.nasa.gov/api/citations/19870020448/downloads/19870020448.pdf (record: https://ntrs.nasa.gov/citations/19870020448). The antenna drive of the solar probe HELIOS, thin bearings in aluminium and titanium, tested at -50 C.

p. 315:
> "The problem was insidious because it offered no clues of its existence in our usual tests until we went to low temperature"

p. 322:
> "Improving the perpendicularity error from 0.8 arcminute to 0.3 arcminute dropped bearing drag at -50°C about 40 percent."

p. 323:
> "rotating the regular flight end plate to different positions on the housing caused even greater effects on torque. In the most favorable position, torque was greatly reduced."

p. 323, his reason: aluminium bar and titanium plate do not shrink the same in every direction.
> "Both the end plate and housing must have been anisotropic and we were fortunate that the effects were compensating at some position of the two."

His drive had two bearings, so a shoulder out of square loaded them. Ours has one ring, so a leaning seat only leans the leg; a seat that is not flat is what loads it.

Our sum: `end_plate.py` and `end_plate.json`.
