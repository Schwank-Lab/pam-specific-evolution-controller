# PAM-specific evolution controller

Robot protocol and stringency controller for high-throughput phage-assisted continuous evolution
(HT-PACE) of SpCas9 variants with new PAM specificities. It runs up to 96 independent lagoons
per plate on a Hamilton Microlab STAR, each with its own dilution rate and punishment-strain
fraction, and updates both every day from qPCR titers. Supplementary Texts 1 and 2 of the
accompanying paper describe the system; the citation will be added on publication.

The repo has two halves:

| | Runs on | What it does |
|---|---|---|
| `prance/`, `protocols/` | the robot PC (Windows, Venus) | Grows host cells, induces mutagenesis, mixes positive (AP) and punishment (PP) strains, dilutes the lagoons every hour, samples them into archive plates |
| `controller/` | any computer | Reads the day's qPCR Ct values and writes the next lagoon config: dilution rate and PP fraction per lagoon |

## Hardware

- Hamilton Microlab STAR with an 8-channel head, CO-RE gripper and iSWAP, run through Venus
- Four Hamilton Heater Shakers (HHS) with 2 ml deep-well plates: AP, PP, induction and lagoon
- BioTek Synergy H1 plate reader on the deck
- On-deck reservoir stations for medium, arabinose, bleach, water and waste:
  [reservoir firmware](https://github.com/Schwank-Lab/medium-reservoir),
  [3D and circuit-board files](https://github.com/GibsonAssembly/Media-and-Wash-Station)

The deck layout is `protocols/deck_prance.lay`. The robot is driven from Python through
[a fork of pyhamilton](https://github.com/melkonyan/pyhamilton) (Chory et al. 2021), which this
repo installs.

## Setup

Requires Python 3.10-3.12 and [Poetry](https://python-poetry.org).

```
poetry install
cp .env.example .env    # optional: Pushover keys for error notifications on your phone
```

Run everything from the repo root, as modules (`python -m protocols.protocol_prance`), since the
protocols find their deck layout and plate-reader files by relative path.

Each round is filmed through a camera stream at `http://localhost:8090` (e.g. iSpy), saved with
`ffmpeg` into the run folder.

## Running a campaign

**1. Start configuration.** One dilution rate (lagoon volumes per hour) and PP fraction for every lagoon:

```
poetry run python run_config/create_lagoon_config.py --dilution 0.5 --pp 0 --num-cols 12
```

**2. Prepare the robot.**

- Pre-grow the source bacteria (1 ml per well); fill the lagoon plate with 500 µl LB with phage.
- Prepare ~400 µl of 200 mM arabinose in the same LB used for bacterial growth.
- Clean the LB and arabinose reservoirs with alcohol (switch on the LB and arabinose pumps on
  both the regular and the maintenance rack for 30-60 s, then drain with only the maintenance
  pumps on). Move the tubing to the medium bottles and flush until no alcohol is left.
- Fill the wash and rinse reservoirs (wash and rinse pumps on both racks).
- Put clean 1 ml tips in tip sockets 1-4, and socket 5 when using both AP and PP.
- Fill plate sockets 3 and 4 with 8 transparent (bacteria) plates each and socket 2 with black
  (phage) plates. Socket 1 of every arrayed deck element is at the user-facing edge.
- PP plate on HHS 1, AP plate on HHS 2, induction plate on HHS 3, lagoon plate on HHS 4
  (`POS_*_HHS` in `protocols/protocol_prance.py`).
- Turn on the robot, the heater-shakers and the plate reader; run the Hamilton maintenance
  Venus asks for.

**3. Run the protocol.**

```
poetry run python -m protocols.protocol_prance --lagoon_config run_config/lagoon_config.json \
    --num_rounds 24 --use_pp --bact_pre_grow --run_bact_checks --run_lagoon_checks
```

The Hamilton Run Control window opens; check that the status bar reads "Idle (instrument)",
not simulation, and press Start. The protocol first dry-runs the error-prone steps (plate
transport out of and back into storage); watch those. One round is an hour. Every fourth round
the lagoons are sampled into an archive plate for qPCR. Logs, plate-reader readings and
recordings go to `runs/<date_time>/`.

Stop with the STOP button in Run Control. If the shakers keep running:
`poetry run python -m protocols.hhs_ctl stop all`.

**4. Update the stringency, once a day.** Measure phage titers in the archived samples by qPCR
(primers in Supplementary Text 1), then split the 384-well export into lagoon plates and
compute the next config from the previous and the current Ct values:

```
poetry run python -m controller.qpcr export_day2.txt --num-cols 12 --out-dir qpcr/day2
poetry run python -m controller.update --config run_config/lagoon_config.json \
    --ct-previous qpcr/day1/Plate1.csv --ct-current qpcr/day2/Plate1.csv \
    --rounds-since-previous 24 --rounds-until-next 24 --target-ct 20 \
    --out run_config/lagoon_config_day2.json
```

The controller estimates each lagoon's phage propagation rate from the Ct change and the
dilution applied in between, and sets the dilution that brings the titer to the target Ct by
the next measurement. When that would need more than 2.5 or less than 0.5 lagoon volumes per
round, or the titer is saturated (Ct < 13), it moves the PP fraction by 0.2 instead. Lagoons
whose phage fell below detection (Ct ≥ 30) get a lower PP fraction and the lowest dilution.

Continue the run with the new config: `--lagoon_config run_config/lagoon_config_day2.json
--continue_from_run runs/<date_time>`.

**Validating the selection logic.** `protocols.protocol_logic_validation` takes the same
arguments but ignores the config's dilution rates: all lagoons start at 1 volume per hour and
get 0.5 more every 3 rounds.

## Tests

```
poetry run pytest
```

The tests run without a robot, against a fake that accepts every command and records it:

- `test_protocol_dry_run.py` runs PRANCE with a different dilution rate and PP fraction in every
  lagoon and checks the recorded pipetting: volumes into the lagoons and the AP/PP mix match the
  config, each lagoon is only ever touched by its own tips, and induction tips are bleached and
  rinsed every round.
- `test_closed_loop.py` runs the controller against a simulated lagoon plate for several days:
  it reaches and holds the target titer, also with measurement noise; raises the PP fraction
  while phage saturate; and backs off when they wash out.
- The rest are unit tests of the controller rules, the qPCR reader and the robot modules.

Before a real run, run the protocol with `--simulate` on the robot PC, which uses Venus's own
simulation mode.

## License

MIT
