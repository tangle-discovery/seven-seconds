# The robot that burned a motor by standing

First source: A. M. Johnson, "Self-Manipulation and Dynamic Transitions for a Legged Robot", PhD thesis, University of Pennsylvania (Kod*lab), 2014, p. 12 (page 24 of the file), on the robot X-RHex in the Mojave desert.
https://kodlab.seas.upenn.edu/uploads/Aaron/JohnsonAaronThesis.pdf

> "in at least one specific instance during a trial in March of 2010, the operator paused the robot in a standing posture while deciding how to proceed, causing a motor to burn out after less than a minute."

Which winding failed is not on file.

Second source: S. Shamoto, Toyota, Japanese patent application JP H07-336807 A, "Drive control device for electric vehicle", filed 6 June 1994, published 22 December 1995, paragraphs 4 and 5.
https://patents.google.com/patent/JPH07336807A/ja

> "同期モータでは、停止している状態ではいずれか１個の相に係るスイッチング素子及びコイルに電流が集中し、発熱が生じる。"

Our translation: in a synchronous motor that is standing still, the current gathers in the switch and the coil of one phase, and heat is made there. He gives the numbers too: that coil carries I and the other two I/2.

His cure is to let the car roll back slowly on the hill:
> "電流が交番し始めるから、電流の一相集中が防止される"

Our translation: because the current begins to alternate, its gathering in one phase is prevented.

Later: Nissan, US 6,114,828, first filed in Japan 26 January 1998, rolls the car back too little for the driver to feel, "thus a phase domain of the motor 5 being varied". WO 2016/174867 A1 gives the factor of two in heat for a servo motor held still.

Looked for and not found: rocking a held joint to and fro on purpose to share heat between phases (searches in English, German and Japanese, 24 December 2026, patents and papers; excerpts only for most results). Toyota's 1994 text points to an older one, utility model S59-126599 of 1983, for cutting torque by coil temperature; only its title could be read.

Our sum: `stand_still.py` and `stand_still.json`.
