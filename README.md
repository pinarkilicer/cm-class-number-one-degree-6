# Sextic CM fields of CM class number one

Magma code accompanying P. Kılıçer, *The CM class number one problem for sextic CM fields*.

## Requirements
- Magma (tested with version X.Y)
- SageMath (for the parallel driver)
- Belabas' `cubic`: https://www.math.u-bordeaux.fr/~kbelabas/research/cubic.html

## Files
- `sexticCM.m` – Algorithm 3.12: reads `cubic` output on stdin and prints the fields found
- `driver.sage` – runs `cubic | magma` in parallel batches of discriminants

## Usage
Set the directory paths in `driver.sage`, then run it with Sage.
Each output line is `[* d, f(X), d_{K+}, h_{K+}, h_K *]`; errors and a summary are written to the `.log` file of each batch.
Class groups are computed under GRH.
