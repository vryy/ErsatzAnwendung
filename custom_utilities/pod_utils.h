/* *********************************************************
*
*   Last Modified by:    $Author: hbui $
*   Date:                $Date: 10 Aug 17 $
*
* ***********************************************************/

#if !defined(KRATOS_POD_UTILS )
#define  KRATOS_POD_UTILS

/* System includes */

#ifdef _OPENMP
#include <omp.h>
#endif

/* External includes */
#include <boost/numeric/bindings/traits/sparse_traits.hpp>
#include <boost/numeric/bindings/traits/matrix_traits.hpp>
#include <boost/numeric/bindings/traits/vector_traits.hpp>
#include <boost/numeric/bindings/traits/ublas_matrix.hpp>
#include <boost/numeric/bindings/traits/ublas_sparse.hpp>
#include <boost/numeric/bindings/traits/ublas_vector.hpp>

#ifdef ERSATZ_APP_USE_MATIO
#include <matio.h>
#endif

/* Project includes */
#include "utilities/timer.h"
#include "includes/ublas_interface.h"

// template for LAPACK function
#ifdef KRATOS_USE_BLAS_LAPACK
extern "C" void dgesvd_(char* JOBU,
             char* JOBVT,
             int* M,
             int* N,
             double* A,
             int* LDA,
             double* S,
             double* U,
             int* LDU,
             double* VT,
             int* LDVT,
             double* WORK,
             int* LWORK,
             int* INFO);

extern "C" void dgetrf_(const int* m, const int* n, double* a, const int* lda,
                    int* ipiv, int* info);

extern "C" void dgetrs_(const char* trans, const int* n, const int* nrhs,
                    const double* a, const int* lda, const int* ipiv,
                    double* b, const int* ldb, int* info);

extern "C" void dgemm_(const char* transa, const char* transb,
                    const int* m, const int* n, const int* k,
                    const double* alpha, const double* a, const int* lda,
                    const double* b, const int* ldb,
                    const double* beta, double* c, const int* ldc);
#endif

namespace Kratos
{

/**@name Kratos Globals */
/*@{ */


/*@} */
/**@name Type Definitions */
/*@{ */

#ifdef ERSATZ_APP_USE_MATIO

template<typename TDataType>
struct MatIoTypeHelper {};

template<>
struct MatIoTypeHelper<double>
{
    static const auto MatlabClassType = MAT_C_DOUBLE;
    static const auto MatlabDataType = MAT_T_DOUBLE;
};

template<>
struct MatIoTypeHelper<int>
{
    static const auto MatlabClassType = MAT_C_INT32;
    static const auto MatlabDataType = MAT_T_INT32;
};

template<>
struct MatIoTypeHelper<long>
{
    static const auto MatlabClassType = MAT_C_INT64;
    static const auto MatlabDataType = MAT_T_INT64;
};

#endif

/*@} */


/**@name  Enum's */
/*@{ */


/*@} */
/**@name  Functions */
/*@{ */



/*@} */
/**@name Kratos Classes */
/*@{ */

/**
 * Mathematical functions for POD operations
 */
class POD_Utils
{
public:
    /**@name Type Definitions */
    KRATOS_CLASS_POINTER_DEFINITION(POD_Utils);

    /*@{ */

    /*@} */
    /**@name Life Cycle
             */
    /*@{ */

    /** Constructor.
     */
    /// Default constructor.
    POD_Utils() {}

    /** Destructor.
     */
    /// Destructor.
    virtual ~POD_Utils() {}

    /*@} */
    /**@name Operators
         */
    /*@{ */

    /*@} */
    /**@name Operations */
    /*@{ */

    /// perform the SVD decomposition on matrix A
    /// On return: A = U * diag(S) * VT
    /// U and VT are orthogonal; S is descending
    static int SVD(const Matrix& rA, Matrix& rU, Vector& rS, Matrix& rVT)
    {
#ifdef KRATOS_USE_BLAS_LAPACK
        char JOBU = 'A';
        char JOBVT = 'A';

        int M = rA.size1();
        int N = rA.size2();

        std::vector<double> A(M*N);
        for(int j = 0; j < N; ++j)
            for(int i = 0; i < M; ++i)
                A[j*M + i] = rA(i, j);

        int LDA = M;
        int LDS = std::min(M, N);
        std::vector<double> S(LDS);

        int LDU = M;
        std::vector<double> U(LDU*M);

        int LDVT = N;
        std::vector<double> VT(LDVT*N);

        // determine the size of WORK
        int LWORK = -1;
        double WORKS = 0;
        int INFO;

        dgesvd_(&JOBU, &JOBVT, &M, &N, A.data(), &LDA, S.data(), U.data(), &LDU, VT.data(), &LDVT, &WORKS, &LWORK, &INFO);

        LWORK = static_cast<int>(WORKS);
        KRATOS_INFO("POD_Utils") << "Required buffer for SVD operations: " << LWORK << std::endl;

        // perform SVD
        std::vector<double> WORK(LWORK);
        dgesvd_(&JOBU, &JOBVT, &M, &N, A.data(), &LDA, S.data(), U.data(), &LDU, VT.data(), &LDVT, WORK.data(), &LWORK, &INFO);

        // export the data
        rU.resize(LDU, M, false);
        for(int j = 0; j < M; ++j)
            for(int i = 0; i < LDU; ++i)
                rU(i, j) = U[j*LDU + i];

        rS.resize(LDS, false);
        for(int i = 0; i < LDS; ++i)
            rS(i) = S[i];

        rVT.resize(LDVT, N, false);
        for(int j = 0; j < N; ++j)
            for(int i = 0; i < LDVT; ++i)
                rVT(i, j) = VT[j*LDVT + i];

        return INFO;
#else
        KRATOS_ERROR << "Lapack is needed for SVD";
#endif
    }

    /// Perform triple matrix multiplication for POD-FEM simulation
    /// A = W^t K V
    /// W and V shall be dense matrices coming from SVD and K is the unreduced stiffness matrix of the system
    static void WtKV(Matrix& rA, const Matrix& rW, const CompressedMatrix& rK, const Matrix& rV)
    {
#ifdef KRATOS_USE_BLAS_LAPACK
        using namespace boost::numeric::ublas;

        const std::size_t fsize = rW.size1(); // full DOFs
        const std::size_t rsize = rV.size2(); // reduced basis size

        if (rK.size1() != fsize || rK.size2() != fsize)
            KRATOS_ERROR << "Incompatible size between stiffness matrix and the reduced matrix size";
        if (rW.size2() != rsize || rV.size1() != fsize)
            KRATOS_ERROR << "Incompatible dimensions between W, K, and V";

        if (rA.size1() != rsize || rA.size2() != rsize)
            rA.resize(rsize, rsize, false);

        if (fsize == 0 || rsize == 0)
        {
            std::fill(rA.data().begin(), rA.data().end(), 0.0);
            return;
        }

        typedef boost::numeric::bindings::traits::sparse_matrix_traits<const CompressedMatrix> matraits;
        const double* values = matraits::value_storage(rK);
        const auto& row_ptr = rK.index1_data();
        const auto& col_idx = rK.index2_data();

        // Step 1: T = K * V (size fsize x rsize, row-major), single pass over sparse K
        std::vector<double> T(fsize * rsize, 0.0);

#ifdef _OPENMP
        #pragma omp parallel for schedule(static) if(fsize > 1024)
#endif
        for (std::ptrdiff_t j_signed = 0; j_signed < static_cast<std::ptrdiff_t>(fsize); ++j_signed)
        {
            const std::size_t j = static_cast<std::size_t>(j_signed);
            const std::size_t row_start = row_ptr[j];
            const std::size_t row_end = row_ptr[j + 1];
            double* T_row = &T[j * rsize];

            for (std::size_t idx = row_start; idx < row_end; ++idx)
            {
                const std::size_t k = col_idx[idx];
                const double val = values[idx];
                const double* V_row = &rV(k, 0);

                for (std::size_t l = 0; l < rsize; ++l)
                {
                    T_row[l] += val * V_row[l];
                }
            }
        }

        // Step 2: A = W^T * T via BLAS dgemm
        // In row-major: A (rsize x rsize) = W^T (rsize x fsize) * T (fsize x rsize)
        // Equivalent column-major view: C_cm (rsize x rsize) = T_cm (rsize x fsize) * W_cm^T (fsize x rsize)
        const int m_blas = static_cast<int>(rsize);
        const int n_blas = static_cast<int>(rsize);
        const int k_blas = static_cast<int>(fsize);
        const int lda = static_cast<int>(rsize); // leading dim of T_cm is rsize
        const int ldb = static_cast<int>(rsize); // leading dim of W_cm is rsize
        const int ldc = static_cast<int>(rsize); // leading dim of A_cm is rsize
        const double alpha = 1.0;
        const double beta = 0.0;
        const char transa = 'N';
        const char transb = 'T';

        dgemm_(&transa, &transb,
            &m_blas, &n_blas, &k_blas,
            &alpha, T.data(), &lda,
            &rW(0, 0), &ldb,
            &beta, &rA(0, 0), &ldc);
#else
        const std::size_t fsize = rW.size1(); // full size
        const std::size_t rsize = rV.size2(); // reduced size

        if (rK.size1() != fsize)
            KRATOS_ERROR << "Incompatible size between stiffness matrix and the reduced matrix size";

        if (rA.size1() != rsize || rA.size2() != rsize)
            rA.resize(rsize, rsize, false);
        noalias(rA) = ZeroMatrix(rsize, rsize);

        typedef boost::numeric::bindings::traits::sparse_matrix_traits<const CompressedMatrix> matraits;
        const double* values = matraits::value_storage(rK);

        // ABC = a_ij x b_jk x c_kl
        std::size_t k, nz;
        for (std::size_t l = 0; l < rsize; ++l)
        {
            for (std::size_t j = 0; j < fsize; ++j)
            {
                nz = rK.index1_data()[j + 1] - rK.index1_data()[j]; // do we need to make check here?
                for (std::size_t inz = 0; inz < nz; ++inz)
                {
                    k = rK.index2_data()[rK.index1_data()[j] + inz];
                    const double val = values[rK.index1_data()[j] + inz];
                    for (std::size_t i = 0; i < rsize; ++i)
                    {
                        rA(i, l) += rW(j, i) * val * rV(k, l);
                    }
                }
            }
        }
#endif
    }

    /**
    * Solve a (small) linear system
    * @param A the given lhs
    * @param x the solution
    * @param b the given rhs
    */
    static int Solve(const Matrix& A, Vector& x, const Vector& b)
    {
#ifdef KRATOS_USE_BLAS_LAPACK
        const std::size_t size = A.size1();
        if (size == 0 || A.size2() != size || b.size() != size)
        {
            return -1;
        }

        const int n = static_cast<int>(size);
        const int nrhs = 1;
        const int lda = n;
        const int ldb = n;

        // Pack A into column-major order for Fortran LAPACK
        std::vector<double> col_major_a(static_cast<std::size_t>(n) * n);
        for (int col = 0; col < n; ++col)
        {
            for (int row = 0; row < n; ++row)
            {
                col_major_a[static_cast<std::size_t>(col) * n + row] = A(row, col);
            }
        }

        // Copy b into x (dgetrs overwrites RHS with the solution in place)
        x.resize(size, false);
        for (std::size_t i = 0; i < size; ++i)
        {
            x(i) = b(i);
        }

        std::vector<int> ipiv(static_cast<std::size_t>(n), 0);
        int info = 0;

        dgetrf_(&n, &n, col_major_a.data(), &lda, ipiv.data(), &info);
        if (info != 0)
        {
            // info > 0: singular matrix; info < 0: invalid argument
            return info;
        }

        const char trans = 'N';
        dgetrs_(&trans, &n, &nrhs, col_major_a.data(), &lda, ipiv.data(),
                &x(0), &ldb, &info);

        return info;
#else
        using namespace boost::numeric::ublas;
        typedef permutation_matrix<std::size_t> pmatrix;
        Matrix Acopy(A);
        const std::size_t size = A.size1();
        pmatrix pm(size);
        const int singular = lu_factorize(Acopy, pm);
        if (!singular)
        {
            noalias(x) = b;
            lu_substitute(Acopy, pm, x);
        }
        return singular;
#endif
    }

#ifdef ERSATZ_APP_USE_MATIO

    ///  List all the variables in the mat file
    static void ListVariables(std::ostream& rOstream, const std::string& filename)
    {
        // 1. Open MAT file in Read-Only mode
        mat_t* matfp = Mat_Open(filename.c_str(), MAT_ACC_RDONLY);
        if (!matfp) {
            KRATOS_ERROR << "Error opening file: " << filename;
        }

        // Force pointer back to first variable
        Mat_Rewind(matfp);

        rOstream << "\nListing variables in '" << filename << "':\n";
        rOstream << "--------------------------------------------------\n";
        rOstream << "Name\t\tType\t\tDimensions\n";
        rOstream << "--------------------------------------------------\n";

        matvar_t* matvar = nullptr;

        // 2. Loop through variable headers using Mat_VarReadNextInfo
        while ((matvar = Mat_VarReadNextInfo(matfp)) != nullptr) {
            rOstream << matvar->name << "\t\t";
            rOstream << get_matlab_class_string(matvar->class_type) << "\t\t";

            // Print dimensions (e.g. 10x20)
            for (int i = 0; i < matvar->rank; ++i) {
                rOstream << matvar->dims[i] << (i < matvar->rank - 1 ? "x" : "");
            }
            rOstream << "\n";

            // 3. Free header metadata memory before reading next
            Mat_VarFree(matvar);
        }

        // 4. Close file handle
        Mat_Close(matfp);
    }

    /// Read Matlab matrix stored in .mat file
    /// It is noted that the variable must be saved using v7.3 format, .e.g,
    /// > save('ew.mat','x',"-v7.3")
    template<typename TMatrixType>
    static TMatrixType ReadMat(const std::string& filename,
                               const std::string& var_name)
    {
        typedef typename TMatrixType::value_type DataType;

        // 1. Open MAT file in Read-Only mode
        mat_t* matfp = Mat_Open(filename.c_str(), MAT_ACC_RDONLY);
        if (!matfp) {
            KRATOS_ERROR << "Error opening file: " << filename;
        }

        // 2. Read variable metadata + data from file
        matvar_t* matvar = Mat_VarRead(matfp, var_name.c_str());
        if (!matvar) {
            Mat_Close(matfp);
            KRATOS_ERROR << "Variable '" << var_name << "' not found in file.";
        }

        // 3. Verify variable shape and type
        if (matvar->rank != 2) {
            Mat_VarFree(matvar);
            Mat_Close(matfp);
            KRATOS_ERROR << "Variable is not a 2D matrix.";
        }

        if (matvar->class_type != MatIoTypeHelper<DataType>::MatlabClassType) {
            Mat_VarFree(matvar);
            Mat_Close(matfp);
            KRATOS_ERROR << "Variable class type and matrix type is not compatible.";
        }

        // Dimensions in MATLAB (Rows x Cols)
        std::size_t rows = matvar->dims[0];
        std::size_t cols = matvar->dims[1];

        // 4. Access raw memory buffer
        // matio stores double arrays as a contiguous column-major double*
        const DataType* data_ptr = static_cast<const DataType*>(matvar->data);

        // 5. Convert Column-Major raw buffer -> Row-Major Boost uBLAS Matrix
        TMatrixType mat(rows, cols);
        std::size_t idx = 0;
        for (std::size_t c = 0; c < cols; ++c) {
            for (std::size_t r = 0; r < rows; ++r) {
                mat(r, c) = data_ptr[idx++];
            }
        }

        // 6. Clean up pointers
        Mat_VarFree(matvar);
        Mat_Close(matfp);

        return mat;
    }

    /// Read Matlab vector stored in .mat file
    template<typename TVectorType>
    static TVectorType ReadVec(const std::string& filename,
                               const std::string& var_name)
    {
        typedef typename TVectorType::value_type DataType;
        typedef typename MatrixVectorTypeSelector<DataType>::MatrixType MatrixType;

        MatrixType mat = ReadMat<MatrixType>(filename, var_name);
        if (mat.size1() != 1 && mat.size2() != 1) {
            KRATOS_WARNING("POD_Utils") << "Variable '" << var_name << "' is not a vector.";
            return Vector();
        }

        if (mat.size1() == 1) {
            // Row vector
            TVectorType vec(mat.size2());
            for (std::size_t j = 0; j < mat.size2(); ++j) {
                vec(j) = mat(0, j);
            }
            return vec;
        }
        else {
            // Column vector
            TVectorType vec(mat.size1());
            for (std::size_t i = 0; i < mat.size1(); ++i) {
                vec(i) = mat(i, 0);
            }
            return vec;
        }
    }

    /// Write a matrix to Matlab's mat file. The output file can be loaded
    /// directly in Matlab using load(filename)
    static void WriteMat(const std::string& filename,
                         const std::string& var_name,
                         const Matrix& A,
                         bool append)
    {
        const std::size_t m = A.size1();
        const std::size_t n = A.size2();

        std::vector<double> col_major_buffer;
        col_major_buffer.reserve(m * n);

        for (size_t col = 0; col < n; ++col) {
            for (size_t row = 0; row < m; ++row) {
                col_major_buffer.push_back(A(row, col));
            }
        }

        WriteMat(filename, var_name, col_major_buffer, m, n, append);
    }

    /// Write a list of column vectors as Mat to Matlab's mat file. The output file can be loaded
    /// directly in Matlab using load(filename)
    static void WriteMat(const std::string& filename,
                         const std::string& var_name,
                         const std::vector<Vector>& V,
                         bool append)
    {
        if (V.empty())
            KRATOS_ERROR << "Input vector list is empty.";

        const std::size_t m = V[0].size();
        const std::size_t n = V.size();

        std::vector<double> col_major_buffer;
        col_major_buffer.reserve(m * n);

        for (size_t col = 0; col < n; ++col) {
            for (size_t row = 0; row < m; ++row) {
                col_major_buffer.push_back(V[col](row));
            }
        }

        WriteMat(filename, var_name, col_major_buffer, m, n, append);
    }

    /// Write a list of column vectors as Mat to Matlab's mat file. The output file can be loaded
    /// directly in Matlab using load(filename)
    static void WriteMat(const std::string& filename,
                         const std::string& var_name,
                         const std::vector<Vector>::const_iterator& it_begin,
                         const std::vector<Vector>::const_iterator& it_end,
                         bool append)
    {
        if (it_begin == it_end)
            KRATOS_ERROR << "Input vector list is empty.";

        const std::size_t m = (*it_begin).size();
        const std::size_t n = std::distance(it_begin, it_end);

        std::vector<double> col_major_buffer;
        col_major_buffer.reserve(m * n);

        for (size_t col = 0; col < n; ++col) {
            for (size_t row = 0; row < m; ++row) {
                col_major_buffer.push_back((*it_begin)(row));
            }
        }

        WriteMat(filename, var_name, col_major_buffer, m, n, append);
    }

    /// Write a vector to Matlab's mat file. The output file can be loaded
    /// directly in Matlab using load(filename)
    static void WriteVec(const std::string& filename,
        const std::string& var_name,
        const Vector& b,
        bool append)
    {
        const std::size_t m = b.size();

        std::vector<double> col_major_buffer;
        col_major_buffer.reserve(m);

        for (size_t row = 0; row < m; ++row) {
            col_major_buffer.push_back(b(row));
        }

        WriteMat(filename, var_name, col_major_buffer, m, 1, append);
    }

    /// Write an integer vector to Matlab's mat file. The output file can be loaded
    /// directly in Matlab using load(filename)
    static void WriteIntegerVec(const std::string& filename,
        const std::string& var_name,
        const MatrixVectorTypeSelector<int>::VectorType& b,
        bool append)
    {
        const std::size_t m = b.size();

        std::vector<int> col_major_buffer;
        col_major_buffer.reserve(m);

        for (size_t row = 0; row < m; ++row) {
            col_major_buffer.push_back(b(row));
        }

        WriteMat(filename, var_name, col_major_buffer, m, 1, append);
    }

    /// Write a matrix to Matlab's mat file. The output file can be loaded
    /// directly in Matlab using load(filename)
    template<typename TDataType>
    static void WriteMat(const std::string& filename,
                         const std::string& var_name,
                         const std::vector<TDataType>& col_major_data, // Flattened matrix
                         std::size_t rows,
                         std::size_t cols,
                         bool append = false)
    {
        // 1. Create MAT file (MAT_FT_MAT73 for v7.3 / HDF5, or MAT_FT_MAT5 for v5)
        mat_t* matfp = nullptr;
        if (append)
        {
            std::ifstream check_file(filename.c_str());
            bool file_exists = check_file.good();
            check_file.close();

            if (file_exists)
            {
                // if the file exists, open it in read-write mode to append
                matfp = Mat_Open(filename.c_str(), MAT_ACC_RDWR);
            }
            else
            {
                // if the file does not exist, create a new MAT file
                matfp = Mat_CreateVer(filename.c_str(), NULL, MAT_FT_MAT73);
            }
        }
        else
        {
            // create a new MAT file (overwrites if exists)
            matfp = Mat_CreateVer(filename.c_str(), NULL, MAT_FT_MAT73);
        }
        if (!matfp) {
            KRATOS_ERROR << "Error creating MAT file\n";
            return;
        }

        // 2. Define dimensions: [rows, cols]
        std::vector<std::size_t> dims = {rows, cols};

        // 3. Create MATLAB variable (Column-major array)
        matvar_t *matvar = Mat_VarCreate(
            var_name.c_str(),
            MatIoTypeHelper<TDataType>::MatlabClassType,
            MatIoTypeHelper<TDataType>::MatlabDataType,
            2,
            dims.data(),
            col_major_data.data(),
            0 // flags
        );

        // 4. Write variable and close file
        Mat_VarWrite(matfp, matvar, MAT_COMPRESSION_NONE);
        Mat_VarFree(matvar);
        Mat_Close(matfp);

        KRATOS_INFO("POD_Utils") << "Successfully written " << var_name << " to Matlab's MAT-file"
                  << " " << filename << std::endl;
    }

    template<typename TDofsArrayType>
    static void SaveSnapshot(const std::string& filename, const TDofsArrayType& rDofSet)
    {
        std::vector<double> values;

        for (auto it = rDofSet.begin(); it != rDofSet.end(); ++it)
        {
            if (it->IsFree())
                values.push_back(it->GetSolutionStepValue());
        }

        Vector dof_vector(values.size());
        std::copy(values.begin(), values.end(), dof_vector.begin());

        WriteVec(filename, "U", dof_vector, false);
    }

#endif // ERSATZ_APP_USE_MATIO

    /*@} */
    /**@name Access */
    /*@{ */


    /*@} */
    /**@name Inquiry */
    /*@{ */


    /*@} */
    /**@name Friends */
    /*@{ */


    /*@} */

private:
    /**@name Static Member Variables */
    /*@{ */


    /*@} */
    /**@name Member Variables */
    /*@{ */


    /*@} */
    /**@name Private Operators*/
    /*@{ */


    /*@} */
    /**@name Private Operations*/
    /*@{ */


    /*@} */
    /**@name Private  Access */
    /*@{ */


    /*@} */
    /**@name Private Inquiry */
    /*@{ */

#ifdef ERSATZ_APP_USE_MATIO
    // Helper to convert matio enum types to readable strings
    static std::string get_matlab_class_string(enum matio_classes class_type) {
        switch (class_type) {
        case MAT_C_DOUBLE:   return "double";
        case MAT_C_SINGLE:   return "single";
        case MAT_C_INT8:     return "int8";
        case MAT_C_UINT8:    return "uint8";
        case MAT_C_INT16:    return "int16";
        case MAT_C_UINT16:   return "uint16";
        case MAT_C_INT32:    return "int32";
        case MAT_C_UINT32:   return "uint32";
        case MAT_C_INT64:    return "int64";
        case MAT_C_UINT64:   return "uint64";
        case MAT_C_CHAR:     return "char / string";
        case MAT_C_STRUCT:   return "struct";
        case MAT_C_CELL:     return "cell";
        default:             return "unknown / complex";
        }
    }
#endif

    /*@} */
    /**@name Un accessible methods */
    /*@{ */


    /*@} */

}; /* Class ClassName */

/*@} */

/**@name Type Definitions */
/*@{ */


/*@} */

}  /* namespace Kratos.*/

#endif /* KRATOS_POD_UTILS  defined */
