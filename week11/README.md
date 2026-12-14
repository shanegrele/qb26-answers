# Week 11 README

## Part1: From Reads to K-mers:
### 1c. (Written, 2-3 sentences) Why do we break reads into k-mers instead of just trying to find overlaps between the full-length reads directly? Hint: think about computational cost with millions of reads.
- When finding overlaps between full-length reads directly, every full-length read is compared to every other, and as the amount of reads increases, the number of comparisons required grows by the square of the number of reads-- this quickly become unfeasible when there are millions of reads. However, when reads are broken into k-mers with overlapping prefixes and suffixes, a dictionary lookup can be used to match k-1mers(nodes), thereby only increasing the amount of comparisons linearly as the number of reads increases.