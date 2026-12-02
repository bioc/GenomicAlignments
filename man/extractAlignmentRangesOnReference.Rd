\name{extractAlignmentRangesOnReference}

\alias{extractAlignmentRangesOnReference}

\title{
  Obtain the ranges of genomic alignments relative to the "reference space"
}

\description{
  Obtain the ranges of genomic alignments relative to the "reference space",
  from their 1-based leftmost mapping POSitions and CIGAR strings.

  Note that \code{extractAlignmentRangesOnReference()} is a convenience
  wrapper to the \code{\link[cigarillo]{cigars_as_ranges_along_ref}()}
  function from the \pkg{cigarillo} package.
}

\usage{
extractAlignmentRangesOnReference(cigar, pos=1L, drop.D.ranges=FALSE, f=NULL)
}

\arguments{
  \item{cigar}{
    A character vector (or factor) containing CIGAR strings.
  }
  \item{pos}{
    Same as the \code{lmmpos} argument of \code{cigars_as_ranges_along_ref()}.
    See \code{?cigarillo::\link[cigarillo]{cigars_as_ranges_along_ref}} in
    the \pkg{cigarillo} package for the details.
  }
  \item{drop.D.ranges}{
    Should the ranges corresponding to a deletion from the
    reference (encoded with a D in the CIGAR) be dropped?
    By default we keep them to be consistent with the pileup tool
    from SAMtools.
    Note that, when \code{drop.D.ranges} is \code{TRUE}, then Ds
    and Ns in the CIGAR are equivalent.
  }
  \item{f}{
    Same as the \code{f} argument of \code{cigars_as_ranges_along_ref()}.
    See \code{?cigarillo::\link[cigarillo]{cigars_as_ranges_along_ref}} in
    the \pkg{cigarillo} package for the details.
  }
}

\value{
  See \code{?cigarillo::\link[cigarillo]{cigars_as_ranges_along_ref}} in
  the \pkg{cigarillo} package for the returned value.
}

\author{Hervé Pagès & P. Aboyoun}

\seealso{
  \itemize{
    \item The \link{GAlignments} container for storing a set of genomic
          alignments.

    \item \code{\link[cigarillo]{cigars_as_ranges_along_ref}} in the
          \pkg{cigarillo} package.

    \item The \link[IRanges]{IRanges}, \link[IRanges]{IRangesList}, and
          \link[IRanges]{RleList} classes in the \pkg{IRanges} package.

    \item The \code{\link[IRanges]{coverage}} generic and methods for
          computing the coverage across a set of ranges or genomic ranges.
  }
}

\examples{
## ---------------------------------------------------------------------
## A. BASIC EXAMPLES
## ---------------------------------------------------------------------

my_cigars <- c("40M2I9M", "3H15M55N4M2I6M2D5M6S",
               "2S10M2000N15M", "3H33M5H")
my_pos <- c(1, 1001, 1,  351)

res1a <- extractAlignmentRangesOnReference(my_cigars, pos=my_pos)
res1a

library(cigarillo)  # for cigars_as_ranges_along_ref()

res1b <- cigars_as_ranges_along_ref(my_cigars,
                               lmmpos=my_pos,
                               ops=setdiff(CIGAR_OPS, "N"),
                               reduce.ranges=TRUE)
stopifnot(identical(res1a, res1b))

res2a <- extractAlignmentRangesOnReference(my_cigars, pos=my_pos,
                               drop.D.ranges=TRUE)
res2a

res2b <- cigars_as_ranges_along_ref(my_cigars,
                               lmmpos=my_pos,
                               ops=setdiff(CIGAR_OPS, c("D", "N")),
                               reduce.ranges=TRUE)
stopifnot(identical(res2a, res2b))

seqnames <- factor(c("chr6", "chr6", "chr2", "chr6"),
                   levels=c("chr2", "chr6"))
extractAlignmentRangesOnReference(my_cigars, pos=my_pos, f=seqnames)

## ---------------------------------------------------------------------
## B. COMPUTE THE COVERAGE OF THE READS STORED IN A BAM FILE
## ---------------------------------------------------------------------
## The information stored in a BAM file can be used to compute the
## "coverage" of the mapped reads i.e. the number of reads that hit any
## given position in the reference genome.
## The following function takes the path to a BAM file and returns an
## object representing the coverage of the mapped reads that are stored
## in the file. The returned object is an RleList object named with the
## names of the reference sequences that actually receive some coverage.

flag0 <- scanBamFlag(isUnmappedQuery=FALSE, isDuplicate=FALSE)

extractCoverageFromBAM <- function(bamfile)
{
  stopifnot(is(bamfile, "BamFile"))
  ## This ScanBamParam object allows us to load only the necessary
  ## information from the file.
  param <- ScanBamParam(flag=flag0, what=c("rname", "pos", "cigar"))
  bam <- scanBam(bamfile, param=param)[[1]]
  ## Note that unmapped reads and reads that are PCR/optical duplicates
  ## have already been filtered out by using the ScanBamParam object
  ## above.
  f <- factor(bam$rname, levels=seqlevels(bamfile))
  irl <- extractAlignmentRangesOnReference(bam$cigar, pos=bam$pos, f=f)
  coverage(irl, width=seqlengths(bamfile))
}

library(Rsamtools)
f1 <- system.file("extdata", "ex1.bam", package="Rsamtools")
cvg <- extractCoverageFromBAM(BamFile(f1))

## extractCoverageFromBAM() is equivalent but slightly more efficient
## than loading a GAlignments object and computing its coverage:
cvg2 <- coverage(readGAlignments(f1, param=ScanBamParam(flag=flag0)))
stopifnot(identical(cvg, cvg2))

## ---------------------------------------------------------------------
## C. PERFORMANCE
## ---------------------------------------------------------------------

if (interactive()) {
  ## We simulate 20 millions aligned reads, all 40-mers. 95% of them
  ## align with no indels. 5% align with a big deletion in the
  ## reference. In the context of an RNAseq experiment, those 5% would
  ## be suspected to be "junction reads".
  set.seed(123)
  nreads <- 20000000L
  njunctionreads <- nreads * 5L / 100L
  cigars <- character(nreads)
  cigars[] <- "40M"
  junctioncigars <- paste(
      paste(10:30, "M", sep=""),
      paste(sample(80:8000, njunctionreads, replace=TRUE), "N", sep=""),
      paste(30:10, "M", sep=""), sep="")
  cigars[sample(nreads, njunctionreads)] <- junctioncigars
  some_fake_rnames <- paste("chr", c(1:6, "X"), sep="")
  rname <- factor(sample(some_fake_rnames, nreads, replace=TRUE),
                  levels=some_fake_rnames)
  pos <- sample(80000000L, nreads, replace=TRUE)

  ## The following takes < 3 sec. to complete:
  system.time(irl1 <- extractAlignmentRangesOnReference(cigars, pos=pos))

  ## The following takes < 4 sec. to complete:
  system.time(irl2 <- extractAlignmentRangesOnReference(cigars, pos=pos,
                                                        f=rname))

  ## The sizes of the resulting objects are about 240M and 160M,
  ## respectively:
  object.size(irl1)
  object.size(irl2)
}
}

\keyword{manip}
