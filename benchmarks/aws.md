# AWS GPU instance for overnight DFT benchmark

## Instance

| field | value |
|---|---|
| instance id | `i-069a6acb572aeae62` |
| type | **g6.4xlarge** (1x NVIDIA L4, 24 GB; 16 vCPU; 60 GB RAM) |
| AMI | `ami-0c0bd0f9e3838fe5c` Deep Learning Base OSS Nvidia Driver GPU AMI (Ubuntu 24.04) 20261208 |
| launched | 2026-12-12T09:35:59Z, on-demand, us-west-2a |
| network | VPC `vpc-0c7b131a02a1b3b85` (aws-controltower-VPC), subnet `subnet-0e1bdfbc00c6b98d6` (hackathon-PublicSubnet1A) |
| security group | `sg-06dd7a63b0a1ebc03` `labile-overnight-sg`, inbound 22 from 192.26.252.1/32 only |
| key pair | `labile-overnight` (ed25519), `~/.ssh/labile-overnight.pem` |
| root | 150 GB gp3 |
| tags | Name=labile-overnight, project=labile, owner=smansfield |
| public IP | 35.87.249.76 (changes on stop/start) |

```bash
ssh -i ~/.ssh/labile-overnight.pem ubuntu@35.87.249.76
```

**Leave running only while in use. Terminate:** `aws ec2 terminate-instances --instance-ids i-069a6acb572aeae62 --profile SAM-scripps --region us-west-2`

### Why g6.4xlarge, not g7e

The account has **no default VPC**. The only public subnet (IGW route) is hackathon-PublicSubnet1A in
**us-west-2a**; the other three subnets are private (NAT only, no inbound SSH). At launch time
us-west-2a had InsufficientInstanceCapacity for g7e.2xlarge, g7e.4xlarge and g6e.2xlarge; AWS said
capacity existed in 2b/2c/2d. Creating a new public subnet in 2b was blocked by the permission
classifier (it changes shared account networking), so it needs Samuel's explicit OK. With a public
subnet in 2b/2c/2d, g7e (RTX PRO 6000, 96 GB, much stronger FP64-limited throughput than L4) should
launch. Both L4 and RTX PRO 6000 are FP64-weak (workstation-class) parts; g7e has far more memory
bandwidth, SMs and VRAM, so expect it to be faster, but that is an inference, not measured here.

## Software

- Driver 620.70.10, CUDA 13.5 (nvcc), toolkits 13.2 to 13.5 in /usr/local
- venv: `~/qc` (system Python 3.12.3, `python3 -m venv`); python is `/home/ubuntu/qc/bin/python`
- gpu4pyscf-cuda13x 1.9.3, gpu4pyscf-libxc-cuda13x 0.9.0, cupy-cuda13x 14.2.0, pyscf 2.15.1,
  pyscf-dispersion 1.7.0, sella 2.6.0, ase 3.30.0
- gpu4pyscf warns it is using cupy as the tensor contraction engine (cutensor not installed).
- Benchmark script: `~/bench.py` (copy of the scratch script), input `~/TS1.xyz`.

## Timing test: TS1 (Boger, 45 atoms, C21N6H18, charge 0, mult 1)

M06-2X-D3(zero) (`xc='M062X'`, `mf.disp='d3zero'`), RKS, density fitting (default auto-aux),
grids level 3, **gas phase** (the reference geometry was optimised with SMD(MeCN); no solvent here),
default SCF guess (no restart). Times are wall clock on the L4. "cold" is the first call in the
process (includes CUDA kernel JIT/caching), "warm" is a second identical call in the same process.

| basis | nao | run | SCF (s) | gradient (s) | total (s) | E (Eh) |
|---|---|---|---|---|---|---|
| def2-SVP | 468 | cold | 62.6 | 12.9 | 75.4 | -1138.20601523 |
| def2-SVP | 468 | warm | 31.5 | 7.4 | 38.9 | -1138.20601523 |
| def2-TZVP | 945 | cold | 107.0 | 25.0 | 132.0 | -1139.46530055 |
| def2-TZVP | 945 | warm | 106.3 | 21.2 | 127.5 | -1139.46530055 |

All four SCFs converged. D3(zero) was accepted by gpu4pyscf (`mf.disp='d3zero'`, via pyscf-dispersion);
not separately checked against a no-D3 run. No errors.

For reference, the SI value for TS1 is E = -1139.508266 Eh at M06-2X-D3/def2-TZVP **SMD(MeCN)**,
Gaussian 09. Our gas-phase TZVP number is 0.0430 Eh (27 kcal/mol) higher. Solvation, grid and DF
differences all contribute; this run is not a reproduction of the SI energy and should not be read
as one. A like-for-like check would need SMD in gpu4pyscf (`mf.SMD()`), which was not tested.

Implication for the overnight plan (inference): on this L4, a 45-atom M06-2X-D3/def2-SVP
energy+gradient costs about 40 s warm, def2-TZVP about 2 min. A Sella TS search of ~50 to 100
gradients is roughly 0.5 to 1 h at SVP, 2 to 3.5 h at TZVP per structure, plus Hessian cost.
