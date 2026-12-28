/* Adapted from rtracklayer/src/twoBit.c by Michael Lawrence (Artistic-2.0). */

#include <kent/common.h>
#include <kent/dnaseq.h>
#include <kent/twoBit.h>

#include "twoBit.h"

#include <S4Vectors_interface.h>
#include <IRanges_interface.h>
#include <XVector_interface.h>

/* Note that errors in the 2bit library provided by Rtwobitlib are reported
   via Rf_error() so there is no need to install abort/warn handlers. */

/* Frees the twoBit struct, if any, and clears the external pointer so that
   the struct can be neither used nor freed again. */
static void free_twoBit_xptr(SEXP r_twoBit) {
  struct twoBit *twoBit = R_ExternalPtrAddr(r_twoBit);

  if (twoBit == NULL)
    return;
  R_ClearExternalPtr(r_twoBit);
  twoBitFree(&twoBit);
}

/* .Call entry point */
/* Returns an external pointer to a twoBit struct. The struct is freed by
   TwoBits_write(), or by the finalizer if it never gets written. */
SEXP DNAString_to_twoBit(SEXP r_dna, SEXP r_mask, SEXP r_seqname) {
  dnaUtilOpen();
  const DNA *dna = CHAR(asChar(r_dna));
  int *mask_start = INTEGER(get_IRanges_start(r_mask));
  int *mask_width = INTEGER(get_IRanges_width(r_mask));
  int mask_count = get_IRanges_length(r_mask);
  SEXP ans;

  /* Create the external pointer first so that the struct is always owned by
     an object with a finalizer, even if an error occurs below. */
  PROTECT(ans = R_MakeExternalPtr(NULL, R_NilValue, R_NilValue));
  setAttrib(ans, R_ClassSymbol, mkString("twoBit"));
  R_RegisterCFinalizerEx(ans, free_twoBit_xptr, FALSE);

  struct dnaSeq *seq = newDnaSeq((DNA *)dna, strlen(dna),
                                 (char *)CHAR(asChar(r_seqname)));
  struct twoBit *twoBit = twoBitFromDnaSeq(seq, FALSE);
  R_SetExternalPtrAddr(ans, twoBit);
  seq->dna = NULL; /* do not free memory owned by R */
  freeDnaSeq(&seq);

  if (mask_count) {
    AllocArray(twoBit->maskStarts, mask_count);
    AllocArray(twoBit->maskSizes, mask_count);
    twoBit->maskBlockCount = mask_count;
  }
  for (int i = 0; i < mask_count; i++) {
    twoBit->maskStarts[i] = mask_start[i] - 1;
    twoBit->maskSizes[i] = mask_width[i];
  }

  UNPROTECT(1);
  return ans;
}

/* .Call entry point */
/* Writes the list of twoBit pointers to disk and frees them. If an error
   occurs they are left untouched, and get freed by their finalizer. */
SEXP TwoBits_write(SEXP r_twoBits, SEXP r_filename) {
  int n = length(r_twoBits);
  struct twoBit *twoBits = NULL, *twoBit_it = NULL;
  const char *msg;

  /* Check everything before opening (and truncating) the file. */
  for (int i = 0; i < n; i++)
    if (R_ExternalPtrAddr(VECTOR_ELT(r_twoBits, i)) == NULL)
      error("'twoBit' pointer %d is no longer valid "
            "(was it already written to a file?)", i + 1);

  /* Link shallow copies of the structs rather than the structs themselves.
     The copies are allocated with R_alloc() so must not be freed. */
  if (n != 0) {
    twoBits = (struct twoBit *) R_alloc(n, sizeof(struct twoBit));
    for (int i = 0; i < n; i++) {
      twoBits[i] = *(struct twoBit *)
                     R_ExternalPtrAddr(VECTOR_ELT(r_twoBits, i));
      twoBits[i].next = i + 1 < n ? twoBits + i + 1 : NULL;
    }
  }

  FILE *file = mustOpen(CHAR(asChar(r_filename)), "wb");
  if (twoBitWriteHeader(twoBits, file, &msg) != 0) {
    carefulClose(&file);
    error("%s", msg); /* 'msg' points to a static buffer */
  }
  for (twoBit_it = twoBits; twoBit_it != NULL; twoBit_it = twoBit_it->next) {
    twoBitWriteOne(twoBit_it, file);
  }
  carefulClose(&file);

  for (int i = 0; i < n; i++)
    free_twoBit_xptr(VECTOR_ELT(r_twoBits, i));

  return R_NilValue;
}

/* .Call entry point */
SEXP TwoBitFile_seqlengths(SEXP r_filename) {
  struct twoBitFile *tbf = twoBitOpen(CHAR(asChar(r_filename)));
  struct twoBitIndex *index;
  int i, n = slCount(tbf->indexList);
  SEXP r_seqlengths, r_seqnames;

  PROTECT(r_seqlengths = allocVector(INTSXP, n));
  r_seqnames = allocVector(STRSXP, n);
  setAttrib(r_seqlengths, R_NamesSymbol, r_seqnames);

  for (index = tbf->indexList, i = 0; index != NULL; index = index->next, i++) {
    SET_STRING_ELT(r_seqnames, i, mkChar(index->name));
    INTEGER(r_seqlengths)[i] = twoBitSeqSize(tbf, index->name);
  }

  twoBitClose(&tbf);
  UNPROTECT(1);

  return r_seqlengths;
}

/* .Call entry point */
SEXP TwoBitFile_read(SEXP r_filename, SEXP r_seqnames, SEXP r_ranges, SEXP lkup)
{
  struct twoBitFile *file = twoBitOpen(CHAR(asChar(r_filename)));
  int *frag_start = INTEGER(get_IRanges_start(r_ranges));
  int *frag_width = INTEGER(get_IRanges_width(r_ranges));
  int frag_count = get_IRanges_length(r_ranges);
  SEXP r_ans_width, r_ans;
  XVectorList_holder r_ans_holder;

  PROTECT(r_ans_width = duplicate(get_IRanges_width(r_ranges)));
  PROTECT(r_ans = alloc_XRawList("DNAStringSet", "DNAString", r_ans_width));
  r_ans_holder = hold_XVectorList(r_ans);
  for (int i = 0; i < frag_count; i++) {
    if (frag_width[i]) { // UCSC library does not like zero width ranges
      struct dnaSeq *frag =
        twoBitReadSeqFrag(file, (char *)CHAR(STRING_ELT(r_seqnames, i)),
                          frag_start[i] - 1, frag_start[i] + frag_width[i] - 1);
      Chars_holder r_ans_elt_holder =
        get_elt_from_XRawList_holder(&r_ans_holder, i);
      /* r_ans_elt_holder.ptr is a const char * so we need to cast it to
         char * before we can write to it */
      Ocopy_bytes_to_i1i2_with_lkup(0, r_ans_elt_holder.length - 1,
        (char *)r_ans_elt_holder.ptr, r_ans_elt_holder.length,
        frag->dna, frag->size,
        INTEGER(lkup), LENGTH(lkup));
      freeDnaSeq(&frag);
    }
  }
  twoBitClose(&file);

  UNPROTECT(2);
  return r_ans;
}
