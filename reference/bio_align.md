# Pairwise sequence alignment

Aligns pairs of DNA, RNA or protein sequences by dynamic programming
with affine gap penalties (Gotoh 1982): global alignment over the whole
length (Needleman and Wunsch 1970) or local alignment of the
best-matching regions (Smith and Waterman 1981). Proteins are scored
with the BLOSUM62 substitution matrix (Henikoff and Henikoff 1992) by
default, nucleotides with a match and mismatch score. A gap of length
`k` costs `gap_open + k * gap_extend`, the convention of
`pwalign::pairwiseAlignment()`, whose scores this function reproduces.

The alignment is written in base R, so it suits genes and proteins up to
a few thousand residues.

## Usage

``` r
bio_align(
  pattern,
  subject,
  type = c("global", "local"),
  substitution = NULL,
  match = 2,
  mismatch = -3,
  gap_open = 10,
  gap_extend = NULL
)
```

## Arguments

- pattern, subject:

  Character vectors of sequences, recycled to a common length; each pair
  is aligned.

- type:

  `"global"` or `"local"`.

- substitution:

  `"blosum62"` (default for proteins) or `"nucleotide"` (match and
  mismatch scores; default for DNA and RNA).

- match, mismatch:

  Scores for nucleotide matches and mismatches.

- gap_open, gap_extend:

  Gap opening and extension penalties (positive numbers). Defaults are
  10 and 4 for nucleotides and 10 and 0.5 for proteins.

## Value

A tibble with one row per pair: `score`, `aligned_pattern`,
`aligned_subject` (with `-` for gaps), `identity` (identical positions
over the alignment length), `length`, `gaps`, and `pattern_start`,
`pattern_end`, `subject_start`, `subject_end` (the aligned region).

## References

Gotoh, O. (1982). An improved algorithm for matching biological
sequences. Journal of Molecular Biology, 162, 705-708.
[doi:10.1016/0022-2836(82)90398-9](https://doi.org/10.1016/0022-2836%2882%2990398-9)

Needleman, S. B. and Wunsch, C. D. (1970). A general method applicable
to the search for similarities in the amino acid sequence of two
proteins. Journal of Molecular Biology, 48, 443-453.
[doi:10.1016/0022-2836(70)90057-4](https://doi.org/10.1016/0022-2836%2870%2990057-4)

Smith, T. F. and Waterman, M. S. (1981). Identification of common
molecular subsequences. Journal of Molecular Biology, 147, 195-197.
[doi:10.1016/0022-2836(81)90087-5](https://doi.org/10.1016/0022-2836%2881%2990087-5)

Henikoff, S. and Henikoff, J. G. (1992). Amino acid substitution
matrices from protein blocks. Proceedings of the National Academy of
Sciences, 89, 10915-10919.
[doi:10.1073/pnas.89.22.10915](https://doi.org/10.1073/pnas.89.22.10915)

## Examples

``` r
bio_align("HEAGAWGHEE", "PAWHEAE")
#> # A tibble: 1 × 10
#>   score aligned_pattern aligned_subject identity length  gaps pattern_start
#>   <dbl> <chr>           <chr>              <dbl>  <int> <int>         <int>
#> 1   3.5 HEAGAWGHEE      ---PAWHEAE           0.3     10     3             1
#> # ℹ 3 more variables: pattern_end <int>, subject_start <int>, subject_end <int>
bio_align("HEAGAWGHEE", "PAWHEAE", type = "local")
#> # A tibble: 1 × 10
#>   score aligned_pattern aligned_subject identity length  gaps pattern_start
#>   <dbl> <chr>           <chr>              <dbl>  <int> <int>         <int>
#> 1  17.5 AWGHE           AW-HE                0.8      5     1             5
#> # ℹ 3 more variables: pattern_end <int>, subject_start <int>, subject_end <int>

# The first 60 bases of two E. coli genes
cds <- substr(ecoli_cds$sequence[1:2], 1, 60)
bio_align(cds[1], cds[2])
#> # A tibble: 1 × 10
#>   score aligned_pattern      aligned_subject identity length  gaps pattern_start
#>   <dbl> <chr>                <chr>              <dbl>  <int> <int>         <int>
#> 1   -90 ATGGCTAAACTGACCAAGC… ATGGC--AGTTGTT…    0.429     63     6             1
#> # ℹ 3 more variables: pattern_end <int>, subject_start <int>, subject_end <int>
```
