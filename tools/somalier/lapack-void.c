// OpenBLAS's own sgetrf_ and slaswp_ return an int, where LAPACK's (and Nim's bindings to them)
// return nothing. WebAssembly traps on a call whose signature differs from the function's, so
// compile.sh renames Nim's calls to these, which have the signature Nim expects

int sgetrf_(int *m, int *n, float *a, int *lda, int *ipiv, int *info);
void sgetrf_void(int *m, int *n, float *a, int *lda, int *ipiv, int *info) {
	sgetrf_(m, n, a, lda, ipiv, info);
}

int slaswp_(int *n, float *a, int *lda, int *k1, int *k2, int *ipiv, int *incx);
void slaswp_void(int *n, float *a, int *lda, int *k1, int *k2, int *ipiv, int *incx) {
	slaswp_(n, a, lda, k1, k2, ipiv, incx);
}
