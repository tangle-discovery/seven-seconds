# Gear model against hardware we did not design

Made by `python analysis/gear/outside.py`. Published numbers carry their page in `outside.json`.

K_LOSS (measured over predicted mesh loss) = 1.85, set on one point, the MIT dynamometer line. Everything else in the loss rows is then a check.

| hardware | quantity | published | ours | error | type | note |
|---|---|---|---|---|---|---|
| KHK MSGA1-18 | allowable torque, bending | 12.1 Nm | 9.9615 | -17.7 % | direct | their allowables and safety factors, our tooth form and load factors |
| KHK MSGA1-18 | allowable torque, surface | 6.37 Nm | 7.3865 | 16.0 % | direct |  |
| KHK MSGA1-18 | mass | 0.02 kg | 0.0259 | 29.5 % | direct | volume at the pitch circle; keyway not removed |
| KHK MSGA1-20 | allowable torque, bending | 14.2 Nm | 11.4619 | -19.3 % | direct | their allowables and safety factors, our tooth form and load factors |
| KHK MSGA1-20 | allowable torque, surface | 8.04 Nm | 9.3135 | 15.8 % | direct |  |
| KHK MSGA1-20 | mass | 0.027 kg | 0.0345 | 27.8 % | direct | volume at the pitch circle; keyway not removed |
| KHK MSGA1-25 | allowable torque, bending | 19.6 Nm | 15.2002 | -22.4 % | direct | their allowables and safety factors, our tooth form and load factors |
| KHK MSGA1-25 | allowable torque, surface | 13.1 Nm | 15.1061 | 15.3 % | direct |  |
| KHK MSGA1-25 | mass | 0.041 kg | 0.0507 | 23.7 % | direct | volume at the pitch circle; keyway not removed |
| KHK MSGA1-30 | allowable torque, bending | 25.1 Nm | 18.9102 | -24.7 % | direct | their allowables and safety factors, our tooth form and load factors |
| KHK MSGA1-30 | allowable torque, surface | 19.0 Nm | 22.295 | 17.3 % | direct |  |
| KHK MSGA1-30 | mass | 0.065 kg | 0.0815 | 25.4 % | direct | volume at the pitch circle; keyway not removed |
| KHK MSGA1-48 | allowable torque, bending | 45.8 Nm | 32.0088 | -30.1 % | direct | their allowables and safety factors, our tooth form and load factors |
| KHK MSGA1-48 | allowable torque, surface | 50.6 Nm | 59.7351 | 18.1 % | direct |  |
| KHK MSGA1-48 | mass | 0.16 kg | 0.1793 | 12.1 % | direct | volume at the pitch circle; keyway not removed |
| KHK MSGA1-50 | allowable torque, bending | 48.1 Nm | 33.4413 | -30.5 % | direct | their allowables and safety factors, our tooth form and load factors |
| KHK MSGA1-50 | allowable torque, surface | 55.1 Nm | 65.0086 | 18.0 % | direct |  |
| KHK MSGA1-50 | mass | 0.18 kg | 0.2114 | 17.4 % | direct | volume at the pitch circle; keyway not removed |
| KHK MSGA1-80 | allowable torque, bending | 83.9 Nm | 54.4918 | -35.1 % | direct | their allowables and safety factors, our tooth form and load factors |
| KHK MSGA1-80 | allowable torque, surface | 147 Nm | 170.5515 | 16.0 % | direct |  |
| KHK MSGA1-80 | mass | 0.47 kg | 0.4689 | -0.2 % | direct | volume at the pitch circle; keyway not removed |
| KHK MSGA1-100 | allowable torque, bending | 103 Nm | 68.157 | -33.8 % | direct | their allowables and safety factors, our tooth form and load factors |
| KHK MSGA1-100 | allowable torque, surface | 224 Nm | 268.0934 | 19.7 % | direct |  |
| KHK MSGA1-100 | mass | 0.69 kg | 0.6903 | 0.0 % | direct | volume at the pitch circle; keyway not removed |
| MIT mini cheetah 6:1 | load proportional loss, K_LOSS = 1 | 0.04 - | 0.0216 | -46.0 % | direct | geometry p.27: Misumi and KHK stock gears m 0.5, 20/40/100, HK0408 needles. This point sets K_LOSS and is then not a check |
| MIT mini cheetah 6:1 | backlash at the output | 17.189 arcmin | 5.5004 | -68.0 % | direct | our play per mesh is for matched ground gears; stock gears carry two to three times that, and the MIT text says nothing was done about it |
| T-Motor / CubeMars AK80-9 | load proportional loss, after tuning on MIT | 0.088 - | 0.0412 | -53.2 % | envelope | tooth counts not on file, 15/52/120 assumed for 9:1; part of their 8.8% may be motor saturation, which their regression cannot separate |
| T-Motor / CubeMars AK80-9 | backlash at the output | 9.0 arcmin | 4.8965 | -45.6 % | envelope |  |
| Wittenstein TP+ 010 MF, 25:1 | efficiency at full load | 0.94 - | 0.951 | 1.2 % | envelope | catalogue figure, includes seals; steel gears in oil or grease at 3000 rpm in |
| Wittenstein TP+ 010 MF, 25:1 | torsional stiffness | 32 Nm/arcmin | 22.0582 | -31.1 % | envelope | ours is teeth, pins and carrier only; theirs adds output shaft or flange, housing and bearings |
| Wittenstein TP+ 010 MF, 25:1 | backlash (theirs is the catalogue limit) | 3.0 arcmin | 6.2873 | 109.6 % | envelope |  |
| Wittenstein TP+ 004 MF, 25:1 | efficiency at full load | 0.94 - | 0.9398 | -0.0 % | envelope | catalogue figure, includes seals; steel gears in oil or grease at 3000 rpm in |
| Wittenstein TP+ 004 MF, 25:1 | torsional stiffness | 12 Nm/arcmin | 8.5695 | -28.6 % | envelope | ours is teeth, pins and carrier only; theirs adds output shaft or flange, housing and bearings |
| Wittenstein TP+ 004 MF, 25:1 | backlash (theirs is the catalogue limit) | 4.0 arcmin | 7.6716 | 91.8 % | envelope |  |
| Apex AB060, 25:1 | efficiency at full load | 0.94 - | 0.9391 | -0.1 % | envelope | catalogue figure, includes seals; steel gears in oil or grease at 3000 rpm in |
| Apex AB060, 25:1 | torsional stiffness | 7 Nm/arcmin | 7.8776 | 12.5 % | envelope | ours is teeth, pins and carrier only; theirs adds output shaft or flange, housing and bearings |
| Apex AB060, 25:1 | backlash (theirs is the catalogue limit) | 7.0 arcmin | 8.2967 | 18.5 % | envelope |  |
| Apex AB042, 25:1 | efficiency at full load | 0.94 - | 0.9294 | -1.1 % | envelope | catalogue figure, includes seals; steel gears in oil or grease at 3000 rpm in |
| Apex AB042, 25:1 | torsional stiffness | 3 Nm/arcmin | 2.8823 | -3.9 % | envelope | ours is teeth, pins and carrier only; theirs adds output shaft or flange, housing and bearings |
| Apex AB042, 25:1 | backlash (theirs is the catalogue limit) | 7.0 arcmin | 10.1447 | 44.9 % | envelope |  |
| Neugart PLE060, 25:1 | efficiency at full load | 0.97 - | 0.9371 | -3.4 % | envelope | maker's figure |
| Neugart PLE060, 25:1 | torsional stiffness | 2.5 Nm/arcmin | 5.5356 | 121.4 % | envelope | ours is teeth, pins and carrier only; theirs adds output shaft or flange, housing and bearings |
| Neugart PLE060, 25:1 | backlash (theirs is the catalogue limit) | 12 arcmin | 8.909 | -25.8 % | envelope |  |
| Neugart PLE040, 25:1 | efficiency at full load | 0.97 - | 0.9293 | -4.2 % | envelope | maker's figure |
| Neugart PLE040, 25:1 | torsional stiffness | 0.9 Nm/arcmin | 2.5825 | 186.9 % | envelope | ours is teeth, pins and carrier only; theirs adds output shaft or flange, housing and bearings |
| Neugart PLE040, 25:1 | backlash (theirs is the catalogue limit) | 19 arcmin | 10.1447 | -46.6 % | envelope |  |
| maxon GP 42 C, 26:1 | efficiency at full load | 0.81 - | 0.9261 | 14.3 % | envelope | maker's figure |
| maxon GP 42 C, 26:1 | backlash (theirs is the catalogue limit) | 48 arcmin | 10.0547 | -79.1 % | envelope |  |
| Unitree G1 knee at 120 Nm | static factor s1_bend_sun |   | 7.7069 |  | direct | steel grade not on file, 18CrNiMo7-6 assumed. A product that survives should come out at or above 1 |
| Unitree G1 knee at 120 Nm | static factor s1_contact_sun |   | 1.6741 |  | direct | steel grade not on file, 18CrNiMo7-6 assumed. A product that survives should come out at or above 1 |
| Unitree G1 knee at 120 Nm | static factor s2_bend_sun |   | 6.3617 |  | direct | steel grade not on file, 18CrNiMo7-6 assumed. A product that survives should come out at or above 1 |
| Unitree G1 knee at 120 Nm | static factor s2_bend_planet |   | 3.6674 |  | direct | steel grade not on file, 18CrNiMo7-6 assumed. A product that survives should come out at or above 1 |
| Unitree G1 knee at 120 Nm | static factor s2_contact_sun |   | 1.3467 |  | direct | steel grade not on file, 18CrNiMo7-6 assumed. A product that survives should come out at or above 1 |
| Unitree G1 knee at 120 Nm | second stage sun contact stress |   | 1782.1342 |  | direct |  |
