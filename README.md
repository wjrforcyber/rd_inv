# Inverter Redistribution

A compact, dependency-free (libc only) port of the `rd_inv` command from [Berkeley ABC](https://github.com/berkeley-abc/abc). It reads a combinational AIGER circuit(with or without choices), redistributes inverters across self-dual (SD) and self-anti-dual (SAD) cut boundaries.

```
usage: ./rd_inv [-vhO] [-i num] [--check] <in.aig> <out.aig>
       redistributes inverters on self-dual / self-anti-dual cuts
       (standalone port of ABC's rd_inv)
  -v       : verbose output
  -O       : optimal local subset policy (the paper's Algorithm 1;
             default is the naive count-based policy)
  -i num   : number of passes [default = 1]
  --check  : simulate input vs output on corner + random patterns
  -h       : print this help
  in.aig   : combinational binary/ASCII AIGER, optionally with the
             'q' choices extension (preserved through the transform)
  out.aig  : output network, binary AIGER; the 'q' choices extension
             is re-emitted when present in the input
```

## What it does

`rd_inv` finds K-feasible cuts (K ≤ 5, priority-filtered, ≤ 250 per node) whose local function is self-dual (`f(x̄) = ¬f(x)`) or self-anti-dual (`f(x̄) = f(x)`) — detected by bit-reversal of the cut's simulated truth table — and flips the complement attributes on the cut boundary (SD: also at the root's fanouts) whenever the count-based policy predicts a net reduction of inverted edges, preferring edges on critical paths (required-level slack ≤ 1).

## The AIGER `q` extension (choices)

ABC can read/dump AIGER file containing choices in ABC9 and ABC now.

## Build & run

```bash
make
```
Example run
```bash
./scripts/example_flow.sh                          # defaults
./scripts/example_flow.sh -a /path/to/abc          # custom ABC binary
./scripts/example_flow.sh -b /path/to/bench.aig    # custom benchmark
./scripts/example_flow.sh -a abc -b hyp.aig        # both
ABC=../../abc/abc BENCH=hyp.aig ./scripts/example_flow.sh   # env form

-a, --abc <path>     ABC binary built from the fork branch rd_inv_qio
-b, --bench <path>   input benchmark (.aig; latches are not supported)
```

## Future work

I have intentionally avoided some conditions that could easily lead to equivalence issues, so there is still room for improvement.

## Cite

If this work enlightens you or helps, please cite the following.

```
@inproceedings{wang2027inverter,
  title     = {Inverter Redistribution through Self-Dual and Self-Anti-Dual Function Transformation},
  author    = {Wang, Jingren and Hu, Guangyu and Chen, Chen and Riener, Heinz and Lin, Shiju and Zhang, Hongce},
  booktitle = {Proceedings of the Asia and South Pacific Design Automation Conference (ASP-DAC)},
  year      = {2027},
  note      = {To appear}
}
```
