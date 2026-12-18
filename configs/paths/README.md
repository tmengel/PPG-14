# configs/paths/

One file per stage with the input locations of that stage, sourced by `setup.sh`: `data.env`, `sim.env`, `analysis.env`. Every variable has a `${VAR:-default}` guard, so a value set in the shell before `source setup.sh` wins. Defaults read the existing production.
