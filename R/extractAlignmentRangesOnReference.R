### =========================================================================
### Low-level CIGAR utilities
### -------------------------------------------------------------------------


### A convenience wrapper to cigars_as_ranges_along_ref().
### This is the only thing in this file that is not deprecated (we keep
### it in GenomicAlignments for now).
extractAlignmentRangesOnReference <- function(cigar, pos=1L,
                                              drop.D.ranges=FALSE, f=NULL)
{
    if (!isTRUEorFALSE(drop.D.ranges))
        stop("'drop.D.ranges' must be TRUE or FALSE")
    ## Not sure why we include "I" operations here since they don't generate
    ## coverage on the reference (they always produce zero-width ranges on the
    ## reference).
    if (drop.D.ranges) {
        ops <- c("M", "=", "X", "I")
    } else {
        ops <- c("M", "=", "X", "I", "D")
    }
    cigars_as_ranges_along_ref(cigar, flags=NULL, lmmpos=pos, f=f, ops=ops,
                               drop.empty.ranges=FALSE, reduce.ranges=TRUE)
}

