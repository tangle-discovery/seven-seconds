# Insulation has a life, not a limit

First source: R. Langlois-Berthelot, "La vie thermique des machines électriques dans les conditions du service" (The thermal life of electrical machines under the conditions of service), engineer-doctor's thesis, Faculty of Sciences, Paris, Gauthier-Villars, 1937.
Scan: https://archive.org/details/IA41539908_0026

Page 7:

> "en appliquant une telle règle, l’ingénieur-électricien s’interdit de mettre à profit une propriété extrêmement utile des isolants, et n'utilise pas rationnellement ces matériaux"

Our translation: by applying such a rule the electrical engineer forbids himself to profit from an extremely useful property of insulation, and does not use these materials rationally. (The rule is the fixed temperature limit.)

Page 9:

> "Il n’y a pas de limite absolue à partir de laquelle la disqualification d’un isolant commence sous l’action de la température; pas plus qu’on ne peut fixer le degré d’usure qui disqualifie un pneumatique d’automobile"

Our translation: There is no absolute limit from which heat begins to disqualify an insulation, any more than one can fix the degree of wear that disqualifies a car tyre.

> "l’isolant perd d’abord toute souplesse, puis devient sec et cassant; enfin, il brunit et noircit"

Our translation: the insulation first loses all suppleness, then becomes dry and brittle; at last it browns and blackens.

Page 10, on the step in temperature that halves the life: 8 degrees for cotton in oil, from laboratory work in the United States; for cotton and paper in air he draws 10 degrees from a large number of tests.

Pages 17 to 19, the sum: time spent at each temperature over the life at that temperature, added up. His third example is a machine that runs every day for 10 hours at full load, 5 hours at reduced load, 1 hour hotter (85 degrees above the room) and 10 minutes hotter still (120 degrees above), over seven years and three seasons:

> "La machine aura, dans ces conditions, une vie sensiblement égale à 7 ans."

He then finds that the ten minutes a day at the highest load use 44.8 percent of the life, the hour a day 17.3 percent, and the five hours at reduced load 1.1 percent.

Page 36, on traction motors, that one would not reach the power the service asks for

> "si l’on s’interdisait, comme pour les moteurs normaux, de mettre à profit la propriété des isolants de tenir en courte durée des températures plus élevées qu’en régime normal"

Our translation: if one forbade oneself, as with ordinary motors, to profit from the ability of insulation to stand, for a short time, higher temperatures than in normal running.

The same page, for a rare emergency, allows a still higher temperature

> "dans la mesure où les soudures pourraient la supporter"

Our translation: as far as the soldered joints could bear it.

Page 36, footnote: the higher limits for short peaks came from the American rules of 1914 and were later struck out of the international rules, while the American rules kept them.

Second source, for today's enamel: Elektrisola, "Enamelled Copper Wire: Manufacturing Program and Technical Data", pages 3 and 6. https://www.elektrisola.com/Download/Enamelled%20wire_eng.pdf

> "Temperature index 20.000 h acc. IEC 60172"

Read by eye off its graph 1 (page 6): the wire labelled for class 200 lasts 20,000 hours near 210 C and 500 hours near 270 C, so its life halves about every 11 C.

Not on file: how our own winding, with its resin and slot liners, ages. Nobody has tested it. Life curves are measured over weeks; reading them at seconds is a guess.

Our sum: `life_purse.py` and `life_purse.json`.
