!> @brief Double precision LAPACK subroutines
!> @details This is the precision that LAPACK "d" routines were compiled with (typically
!> double precision, unless a special compiler option was used while compiling
!> LAPACK). This "dp" is only used in lapack.f90
!> The "d" routines data type is defined as "double precision", so
!> we make "dp" the same kind as 0.d0 ("double precision"), so
!> as long as LAPACK and this file were compiled with the same compiler options,
!> it will be consistent. (If for example all double precision is promoted to
!> quadruple precision, it will be promoted both in LAPACK and here.)
!>
!> The remaining documentation is taken from [LAPACK](http://www.netlib.org/lapack/explore-html/index.html) and can be augmented by the [quick reference guide](https://www.maths.tcd.ie/~domijank/lapack.pdf)
module lapack
implicit none

integer, parameter:: dp=kind(0.d0)

interface

    SUBROUTINE DGESV( N, NRHS, A, LDA, IPIV, B, LDB, INFO )
    import :: dp
    INTEGER            INFO, LDA, LDB, N, NRHS
    INTEGER            IPIV( * )
    REAL(dp)           A( LDA, * ), B( LDB, * )
    END SUBROUTINE

    SUBROUTINE DSYSV( UPLO, N, NRHS, A, LDA, IPIV, B, LDB, WORK, LWORK, INFO )
    import :: dp
    CHARACTER          UPLO
    INTEGER            INFO, LDA, LDB, LWORK, N, NRHS
    INTEGER            IPIV( * )
    REAL(dp)           A( LDA, * ), B( LDB, * ), WORK( * )
    END SUBROUTINE

    SUBROUTINE DSYTRS( UPLO, N, NRHS, A, LDA, IPIV, B, LDB, INFO )
    import :: dp
    CHARACTER          UPLO
    INTEGER            INFO, LDA, LDB, N, NRHS
    INTEGER            IPIV( * )
    REAL(dp)           A( LDA, * ), B( LDB, * )
    END SUBROUTINE

    SUBROUTINE DSYTRF( UPLO, N, A, LDA, IPIV, WORK, LWORK, INFO )
    import :: dp
    CHARACTER          UPLO
    INTEGER            INFO, LDA, LWORK, N
    INTEGER            IPIV( * )
    REAL(dp)           A( LDA, * ), WORK( * )
    END SUBROUTINE

    SUBROUTINE DSYEVD( JOBZ, UPLO, N, A, LDA, W, WORK, LWORK, IWORK, &
                       LIWORK, INFO )
    import :: dp
    CHARACTER          JOBZ, UPLO
    INTEGER            INFO, LDA, LIWORK, LWORK, N
    INTEGER            IWORK( * )
    REAL(dp)           A( LDA, * ), W( * ), WORK( * )
    END SUBROUTINE

    SUBROUTINE DSYEVX( JOBZ, RANGE, UPLO, N, A, LDA, &
                       VL, VU, IL, IU, ABSTOL, M, W, Z, LDZ, WORK, &
                       LWORK, IWORK, IFAIL, INFO )
    import :: dp
    CHARACTER          JOBZ, RANGE, UPLO
    INTEGER            IL, INFO, IU, LDA, LDZ, LWORK, M, N
    REAL(dp)           ABSTOL, VL, VU
    INTEGER            IFAIL( * ), IWORK( * )
    REAL(dp)           A( LDA, * ), W( * ), WORK( * ), &
                       Z( LDZ, * )
    END SUBROUTINE

    SUBROUTINE DSYGVD( ITYPE, JOBZ, UPLO, N, A, LDA, B, LDB, W, WORK, &
                       LWORK, IWORK, LIWORK, INFO )
    import :: dp
    CHARACTER          JOBZ, UPLO
    INTEGER            INFO, ITYPE, LDA, LDB, LIWORK, LWORK, N
    INTEGER            IWORK( * )
    REAL(dp)           A( LDA, * ), B( LDB, * ), W( * ), WORK( * )
    END SUBROUTINE

    REAL(dp) FUNCTION DLAMCH( CMACH )
    import :: dp
    CHARACTER          CMACH
    END FUNCTION

    SUBROUTINE DSYEVR( JOBZ, RANGE, UPLO, N, A, LDA, VL, VU, IL, IU, &
                       ABSTOL, M, W, Z, LDZ, ISUPPZ, WORK, LWORK, &
                       IWORK, LIWORK, INFO )
    import :: dp
    CHARACTER          JOBZ, RANGE, UPLO
    INTEGER            IL, INFO, IU, LDA, LDZ, LIWORK, LWORK, M, N
    REAL(dp)           ABSTOL, VL, VU
    INTEGER            ISUPPZ( * ), IWORK( * )
    REAL(dp)           A( LDA, * ), W( * ), WORK( * ), Z( LDZ, * )
    END SUBROUTINE

    SUBROUTINE DPOTRF( UPLO, N, A, LDA, INFO )
    import :: dp
    CHARACTER          UPLO
    INTEGER            INFO, LDA, N
    REAL(dp)           A( LDA, * )
    END SUBROUTINE

    SUBROUTINE DPOTRS( UPLO, N, NRHS, A, LDA, B, LDB, INFO )
    import :: dp
    CHARACTER          UPLO
    INTEGER            INFO, LDA, LDB, N, NRHS
    REAL(dp)           A( LDA, * ), B( LDB, * )
    END SUBROUTINE

    SUBROUTINE DTRSM( SIDE, UPLO, TRANSA, DIAG, M, N, ALPHA, A, LDA, &
                      B, LDB )
    import :: dp
    CHARACTER          SIDE, UPLO, TRANSA, DIAG
    INTEGER            LDA, LDB, M, N
    REAL(dp)           ALPHA
    REAL(dp)           A( LDA, * ), B( LDB, * )
    END SUBROUTINE

    SUBROUTINE DSYGST( ITYPE, UPLO, N, A, LDA, B, LDB, INFO )
    import :: dp
    CHARACTER          UPLO
    INTEGER            INFO, ITYPE, LDA, LDB, N
    REAL(dp)           A( LDA, * ), B( LDB, * )
    END SUBROUTINE

    SUBROUTINE DGEMM( TRANSA, TRANSB, M, N, K, ALPHA, A, LDA, B, LDB, &
                      BETA, C, LDC )
    import :: dp
    CHARACTER          TRANSA, TRANSB
    INTEGER            K, LDA, LDB, LDC, M, N
    REAL(dp)           ALPHA, BETA
    REAL(dp)           A( LDA, * ), B( LDB, * ), C( LDC, * )
    END SUBROUTINE

    SUBROUTINE DSYMM( SIDE, UPLO, M, N, ALPHA, A, LDA, B, LDB, BETA, &
                      C, LDC )
    import :: dp
    CHARACTER          SIDE, UPLO
    INTEGER            LDA, LDB, LDC, M, N
    REAL(dp)           ALPHA, BETA
    REAL(dp)           A( LDA, * ), B( LDB, * ), C( LDC, * )
    END SUBROUTINE

    SUBROUTINE DSYMV( UPLO, N, ALPHA, A, LDA, X, INCX, BETA, Y, INCY )
    import :: dp
    CHARACTER          UPLO
    INTEGER            INCX, INCY, LDA, N
    REAL(dp)           ALPHA, BETA
    REAL(dp)           A( LDA, * ), X( * ), Y( * )
    END SUBROUTINE

    SUBROUTINE DSBMV( UPLO, N, K, ALPHA, A, LDA, X, INCX, BETA, Y, INCY )
    import :: dp
    CHARACTER          UPLO
    INTEGER            INCX, INCY, K, LDA, N
    REAL(dp)           ALPHA, BETA
    REAL(dp)           A( LDA, * ), X( * ), Y( * )
    END SUBROUTINE

    SUBROUTINE DPBTRF( UPLO, N, KD, AB, LDAB, INFO )
    import :: dp
    CHARACTER          UPLO
    INTEGER            INFO, KD, LDAB, N
    REAL(dp)           AB( LDAB, * )
    END SUBROUTINE

    SUBROUTINE DPBTRS( UPLO, N, KD, NRHS, AB, LDAB, B, LDB, INFO )
    import :: dp
    CHARACTER          UPLO
    INTEGER            INFO, KD, LDAB, LDB, N, NRHS
    REAL(dp)           AB( LDAB, * ), B( LDB, * )
    END SUBROUTINE

    SUBROUTINE DGBTRF( M, N, KL, KU, AB, LDAB, IPIV, INFO )
    import :: dp
    INTEGER            INFO, KL, KU, LDAB, M, N
    INTEGER            IPIV( * )
    REAL(dp)           AB( LDAB, * )
    END SUBROUTINE

    SUBROUTINE DGBTRS( TRANS, N, KL, KU, NRHS, AB, LDAB, IPIV, B, LDB, &
                       INFO )
    import :: dp
    CHARACTER          TRANS
    INTEGER            INFO, KL, KU, LDAB, LDB, N, NRHS
    INTEGER            IPIV( * )
    REAL(dp)           AB( LDAB, * ), B( LDB, * )
    END SUBROUTINE

    SUBROUTINE DSYEV( JOBZ, UPLO, N, A, LDA, W, WORK, LWORK, INFO )
    import :: dp
    CHARACTER          JOBZ, UPLO
    INTEGER            INFO, LDA, LWORK, N
    REAL(dp)           A( LDA, * ), W( * ), WORK( * )
    END SUBROUTINE

    SUBROUTINE DSYGV( ITYPE, JOBZ, UPLO, N, A, LDA, B, LDB, W, WORK, &
                      LWORK, INFO )
    import :: dp
    CHARACTER          JOBZ, UPLO
    INTEGER            INFO, ITYPE, LDA, LDB, LWORK, N
    REAL(dp)           A( LDA, * ), B( LDB, * ), W( * ), WORK( * )
    END SUBROUTINE
end interface

contains

end module
