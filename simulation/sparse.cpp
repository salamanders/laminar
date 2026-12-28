// Optional macOS 15.5+ sparse direct solve, for a NumPy-only environment.
#include <Accelerate/Accelerate.h>
extern "C" int solve_coo(int n, long nz, int *i, int *j, double *values, double *rhs) {
    auto a = SparseConvertFromCoordinate(n,n,nz,1,SparseAttributes_t{},i,j,values);
    auto lu = SparseFactor(SparseFactorizationLU, a);
    int status = lu.status;
    if (!status) SparseSolve(lu, DenseVector_Double{n,rhs});
    SparseCleanup(lu);
    SparseCleanup(a);
    return status;
}
