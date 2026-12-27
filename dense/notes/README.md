# Notes that sit on the parts

One JSON object per line, in `motor.jsonl` (stator core, winding, rotor, motor housing, board, wiring) and `gear.jsonl` (both stages, output, gear housing, thigh, shin, ankle, foot). A visitor touches a part; its note answers from beside it.

    {"id": "short-name", "parts": ["stage_two.ring2", "stage_two.planet"],        # subsystem.kind as in dense/out/*/manifest.json; a trailing * is allowed
     "name": "Ring gear, second stage",
     "surprise": "...",      # first line a visitor reads, at most 90 characters: the thing that makes them stop
     "does": "...", "why": "...", "made": "...", "fails": "...", "learned": "...",       # at most 200 characters each; leave out what you cannot say truthfully
     "numbers": [{"text": "1.61 against tooth root bending at 140 N·m", "status": "computed", "from": "analysis/gear/..."}],        # status: published, measured, computed, assumed
     "sources": [{"who": "...", "what": "...", "year": 1937, "page": "416", "url": "https://...", "words": "the words that support it"}],
     "frontier": "standing-still"}                                                 # id of a row in frontier.jsonl, if one belongs here

Rules: nothing invented; a claim a stranger could doubt has a source with page and words, or says "assumed". Numbers about this machine come from files here and name them. "learned" is what the people who ran such machines found out, usually by breaking one. Plain words, active verbs, no em dashes, no lecture.
