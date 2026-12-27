# Which question to push, and who had already answered

Written 2026-12-24, before the map of designs was run, and added to at 02:30Z. Every query is listed at the end. IEEE papers behind the paywall were read as abstracts only: that is a gap.

## (b) Quasi-direct drive or high ratio, separated by a fall: largely answered

- A. Shu and others, DLR and ETH, 2026, "What Gear Ratio Makes QDD Actuators Robust Against Impacts?", https://elib.dlr.de/228065/1/QDD_impact_robustness_13_copyright.pdf, p. 6:
> "there is no universal gear-ratio limit for QDD-like actuators with regards to impact robustness. Instead, the relevant boundary depends on the ratio between reflected motor inertia and the apparent link inertia of the specific use case."
  They put the soft boundary at a reflected motor inertia of about 1.18 times the link's.
- P. Wensing and others, MIT, 2017, "Proprioceptive Actuator Design in the MIT Cheetah", https://www.mit.edu/~pwensing/Papers/Wensing_et_al-2017-TRO.pdf: impact mitigation factor.

What is left there is a number for our knee, not a question.

## (a) What limits torque per kilogram: answered for a motor alone, running for ever

- A. Bocchese, J. K. Nøland, N. Bianchi and others, ICEM 2020, "Maximum Torque Density Limit for Surface-Cooled SPM Machines", https://doi.org/10.1109/icem49940.2020.9270815, abstract:
> "It is shown that it is possible to determine a maximum limit for the torque density of a machine and the configuration used to get it. A parametric sensitivity analysis is carried out to analyze the influence of some typical parameters on the maximum torque density."
  No gear, no housing, no hold time (abstract only read).
- E. Saerens, S. Crispel and others, VUB, 2019 and 2020, scaling laws for gearboxes and motor-gearbox pairs, https://biblio.vub.ac.be/vubirfiles/64091963/Scaling_Laws_Motor_Gearbox_IROS2020.pdf: from catalogues, no time.
- S. Seok and others, MIT, 2012; K. Urs and others, Michigan, 2022, https://arxiv.org/pdf/2202.12365: metrics against gap radius and inertia, no time.
- A. Mazumdar and others, Sandia, 2016, https://www.osti.gov/servlets/purl/1369514: better cooling measured, continuous torque only.

## (c) What a peak means: complained about, given a test, never priced

- M. Sunbeam, 2025, "Human-Level Actuation for Humanoids", https://arxiv.org/pdf/2511.06796, says why and proposes a test:
> "Peak-torque specs often reflect brief bursts (< 500 ms)"
- P. Arumugam, E. K. Amankwah, A. Walker, C. Gerada, Nottingham, 2017, a short duty motor for extreme conditions, one duty each, no gear, https://doi.org/10.1109/tie.2017.2711555
- C. Sciascera, Nottingham thesis, 2017, "Design of short time duty permanent magnet electrical machines", https://repository.nottingham.ac.uk/bitstreams/498cd452-04bf-4b60-a0f2-a35388b147f6/download, p. 204: letting insulation life replace a fixed temperature buys 19 percent torque.
- V. Troshin, I. Komakhidze, A. Abakarov, 2026, minutes to thermal shutdown of a Unitree Go2, https://doi.org/10.5281/zenodo.24458294: one robot as built, no redesign.

- K. Urs and others, Michigan, 2022, "Design and Characterization of 3D Printed, Open-Source Actuators for Legged Locomotion", https://arxiv.org/pdf/2202.12395, p. 7 and p. 10. One built actuator with its hold times: 19.1 N·m for 2 s, 7.5 N·m for 20 s, 4.4 N·m for ever. Under their table:
> "Mini Cheetah (“MC”) peak torque duration was not provided"
- D. Kim, H. C. Choi, D. Choi, J. Hwangbo and others, 2026, "RAIPAL: A Powerful and Agile Humanoid Arm for Human Tasks", https://arxiv.org/pdf/2611.04334, Table II and equation 6. One built actuator, 180 N·m for 26 s and 56 N·m for 30 min at 1.50 kg, and the law at high load that torque squared times time is constant:
> "At high loads, Joule heating rises faster than conductive spreading to the chassis, so short-duration overloads are bounded by a quasi-adiabatic relation"
- X. Huang, J. Dong, H. Zhao, 2026, "Task-Oriented Co-Design and Optimization of Geared Actuators for Robotic Applications", https://arxiv.org/pdf/2609.22795. The nearest search to ours: motor and gear together, many candidates. It scores rated torque per kilogram and a jump, and gives no hold time.
- A. Singh and others, 2025, "COMPAct", https://arxiv.org/pdf/2510.07197. Four gearbox kinds searched for a given motor. No heat, no hold time.

So the curve of torque against time for one actuator as built is known, and it is steep: torque falls 2.5 times from 2 s to 20 s in the Michigan actuator. What is not known is the other curve, where the actuator may be redesigned for each hold time.

## Not found anywhere

The least mass of a whole geared joint as a function of the seconds its peak is held, and the hold time at which the thing that stops it changes from iron and magnet, to copper, to skin. That is the question. Our hand sketch is `seconds_for_grams.py`.

## Every query

archive.org: whole volumes read by phrase search, not queried for this question.

arXiv, export.arxiv.org/api/query:
- all:"peak torque" AND all:actuator AND all:thermal (2 papers)
- all:"torque density" AND all:gear AND all:robot (7)
- all:humanoid AND all:actuator AND all:thermal (6)
- all:motor AND all:"winding temperature" AND all:robot (1)
- all:actuator AND all:"gear ratio" AND all:optimization AND all:mass (6)
- abs:"scaling laws" AND abs:actuator (none on motors)
- abs:"torque density" AND abs:actuator (14)
- abs:"torque density" AND abs:thermal AND abs:motor (2)
- abs:overload AND abs:motor AND abs:thermal AND cat:eess.SY (1)
- abs:actuator AND abs:"thermal limits" (7)
- abs:"specific torque" AND abs:actuator (2)
- abs:motor AND abs:gearbox AND abs:"co-design" AND cat:cs.RO (3)
- none found for: abs:"short-duty" AND abs:motor; abs:"peak torque" AND abs:duration AND abs:motor; abs:"hold time" AND abs:actuator AND abs:mass; abs:"design space" AND abs:"electric motor" AND abs:robot; abs:"continuous torque" AND abs:"peak torque"
- no answer from the server: abs:"torque density" AND abs:cooling

OpenAlex, api.openalex.org/works: torque per mass limit robot actuator motor thermal magnetic sensitivity cooling steel magnet gear ratio; peak torque duration thermal robot actuator legged seconds overload; optimal gear ratio actuator mass minimum motor gearbox combined mass thermal limit; short duty overload permanent magnet motor optimal slot tooth split torque density time; scaling laws electric motor robot torque density gap radius thermal; design short time duty electrical machines actuator aerospace duty duration optimal; robotic actuator peak torque continuous torque thermal model winding housing time constant legged robot; actuator selection framework legged robots motor gearbox catalog map gear ratio torque density inertia; quasi-direct drive actuator humanoid torque density optimization motor planetary; thermal limits of peak torque proprioceptive actuators; sensitivity of permanent magnet machine torque density to magnet remanence, slot fill, core saturation, cooling; fundamental limits torque density electrical machines thermal magnetic; humanoid actuator peak torque duration standard rating seconds continuous; torque density metric misleading actuator peak continuous robot; robot joint module test method peak torque duration winding temperature; optimal actuator design knee joint humanoid motor and planetary gear co-optimization thermal; S2 duty robot joint motor design short-time torque; actuator mass minimization thermal constraint gear strength constraint active constraint electric robot joint; design space exploration frameless motor gearbox robot actuator thousands of designs; co-design motor geometry gear ratio legged robot optimization torque density heat dissipation.

The search service Exa, answered: gear ratio and impact, Seok, Saerens, Rezazadeh and Hurst, Haddadin, Urs, humanoid gearbox failure in falls. Refused with "429, too many requests" and so not searched: nine queries on peak duration and shadow price, four with site words.

Web search limited to one site: arxiv.org (robot actuator mass versus peak torque duration thermal limit motor gearbox optimization torque density seconds); ieeexplore, mdpi and sciencedirect (transient torque density permanent magnet motor optimal design overload duration weight gearbox trade-off); ieeexplore, asme and frontiersin (peak torque definition duration, torque per kilogram versus hold time).
