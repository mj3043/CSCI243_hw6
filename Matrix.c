// File: Matrix.c
// Implementation of the Matrix ADT
// Author: Munkh-Orgil Jargalsaikhan (mj3043)
// Course: CSCI 243 - Mechanics of Programming
// Homework 6: Matrix ADT
// Date: October 30, 2025
//
// This file implements an opaque Matrix Abstract Data Type (ADT) using a dynamically
// allocated 2D float array. The matrix is 1-indexed in the public API but uses 0-indexed
// internal storage. Square matrices are initialized to the identity matrix; others to zero.
//
// All memory is safely allocated and freed. The print function uses "%8.3f" format
// for exact 8-character right-aligned fields with 3 decimal places, matching test expectations.

#include "Matrix.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

// =============================================================================
// STRUCT DEFINITION
// =============================================================================

struct matrix_st {
    size_t rows;     // Number of rows in the matrix
    size_t cols;     // Number of columns in the matrix
    float **data;    // 2D array: data[row-1][col-1] for 1-based public indexing
};

// =============================================================================
// HELPER FUNCTIONS (STATIC)
// =============================================================================

/**
 * Allocates a 2D float array of given dimensions.
 * Returns NULL on failure; caller must free with free_2d().
 */
static float **alloc_2d(size_t rows, size_t cols) {
    float **arr = malloc(rows * sizeof(float *));
    if (!arr) return NULL;

    for (size_t i = 0; i < rows; ++i) {
        arr[i] = malloc(cols * sizeof(float));
        if (!arr[i]) {
            // Clean up any previously allocated rows
            for (size_t j = 0; j < i; ++j) {
                free(arr[j]);
            }
            free(arr);
            return NULL;
        }
    }
    return arr;
}

/**
 * Frees a 2D array allocated by alloc_2d().
 */
static void free_2d(float **arr, size_t rows) {
    if (!arr) return;
    for (size_t i = 0; i < rows; ++i) {
        free(arr[i]);
    }
    free(arr);
}

/**
 * Validates that (row, col) is within 1-based bounds.
 */
static bool valid_cell(const Matrix mat, size_t row, size_t col) {
    return row >= 1 && row <= mat->rows && col >= 1 && col <= mat->cols;
}

/**
 * Validates that row is within 1-based bounds.
 */
static bool valid_row(const Matrix mat, size_t row) {
    return row >= 1 && row <= mat->rows;
}

// =============================================================================
// PUBLIC ADT FUNCTIONS
// =============================================================================

/**
 * Creates a new matrix with given dimensions.
 * Square matrices are initialized to identity; others to zero.
 * Returns NULL on invalid input or allocation failure.
 */
Matrix mat_create(size_t rows, size_t cols) {
    if (rows == 0 || cols == 0) return NULL;

    Matrix mat = malloc(sizeof(struct matrix_st));
    if (!mat) return NULL;

    mat->rows = rows;
    mat->cols = cols;
    mat->data = alloc_2d(rows, cols);
    if (!mat->data) {
        free(mat);
        return NULL;
    }

    // Initialize all elements to zero
    for (size_t i = 0; i < rows; ++i) {
        for (size_t j = 0; j < cols; ++j) {
            mat->data[i][j] = 0.0f;
        }
    }

    // Set diagonal to 1.0 if square
    if (rows == cols) {
        for (size_t i = 0; i < rows; ++i) {
            mat->data[i][i] = 1.0f;
        }
    }

    return mat;
}

/**
 * Frees all memory associated with the matrix.
 */
void mat_destroy(Matrix mat) {
    if (mat) {
        free_2d(mat->data, mat->rows);
        free(mat);
    }
}

/**
 * Initializes matrix with values from a 1D float array in row-major order.
 */
void mat_init(Matrix mat, const float data[]) {
    if (!mat || !data) return;

    for (size_t i = 0; i < mat->rows; ++i) {
        for (size_t j = 0; j < mat->cols; ++j) {
            mat->data[i][j] = data[i * mat->cols + j];
        }
    }
}

/**
 * Creates a deep copy of the matrix.
 */
Matrix mat_duplicate(const Matrix mat) {
    if (!mat) return NULL;

    Matrix dup = mat_create(mat->rows, mat->cols);
    if (!dup) return NULL;

    for (size_t i = 0; i < mat->rows; ++i) {
        memcpy(dup->data[i], mat->data[i], mat->cols * sizeof(float));
    }

    return dup;
}

/**
 * Compares two matrices for equality (same dimensions and values).
 */
bool mat_equals(const Matrix m1, const Matrix m2) {
    if (!m1 || !m2) return false;
    if (m1->rows != m2->rows || m1->cols != m2->cols) return false;

    for (size_t i = 0; i < m1->rows; ++i) {
        for (size_t j = 0; j < m1->cols; ++j) {
            if (m1->data[i][j] != m2->data[i][j]) return false;
        }
    }
    return true;
}

/**
 * Multiplies every element in the matrix by a scalar.
 */
void mat_scalar_mult(Matrix mat, float data) {
    if (!mat) return;

    for (size_t i = 0; i < mat->rows; ++i) {
        for (size_t j = 0; j < mat->cols; ++j) {
            mat->data[i][j] *= data;
        }
    }
}

/**
 * Performs matrix multiplication: result = m1 * m2
 * Returns NULL if dimensions are incompatible.
 */
Matrix mat_mult(const Matrix m1, const Matrix m2) {
    if (!m1 || !m2 || m1->cols != m2->rows) return NULL;

    size_t M = m1->rows;
    size_t N = m2->cols;
    size_t K = m1->cols;

    Matrix result = mat_create(M, N);
    if (!result) return NULL;

    for (size_t i = 0; i < M; ++i) {
        for (size_t j = 0; j < N; ++j) {
            float sum = 0.0f;
            for (size_t k = 0; k < K; ++k) {
                sum += m1->data[i][k] * m2->data[k][j];
            }
            result->data[i][j] = sum;
        }
    }

    return result;
}

/**
 * Retrieves a single cell value (1-based indexing).
 */
Status mat_get_cell(const Matrix mat, float *data, size_t row, size_t col) {
    if (!mat || !data) return BadRowNumber;
    if (!valid_cell(mat, row, col)) {
        return (row < 1 || row > mat->rows) ? BadRowNumber : BadColNumber;
    }

    *data = mat->data[row - 1][col - 1];
    return Success;
}

/**
 * Copies an entire row into a user-provided array.
 */
Status mat_get_row(const Matrix mat, float data[], size_t row) {
    if (!mat || !data) return BadRowNumber;
    if (!valid_row(mat, row)) return BadRowNumber;

    memcpy(data, mat->data[row - 1], mat->cols * sizeof(float));
    return Success;
}

/**
 * Sets a single cell value (1-based indexing).
 */
Status mat_set_cell(Matrix mat, float data, size_t row, size_t col) {
    if (!mat) return BadRowNumber;
    if (!valid_cell(mat, row, col)) {
        return (row < 1 || row > mat->rows) ? BadRowNumber : BadColNumber;
    }

    mat->data[row - 1][col - 1] = data;
    return Success;
}

/**
 * Sets an entire row from a user-provided array.
 */
Status mat_set_row(Matrix mat, const float data[], size_t row) {
    if (!mat || !data) return BadRowNumber;
    if (!valid_row(mat, row)) return BadRowNumber;

    memcpy(mat->data[row - 1], data, mat->cols * sizeof(float));
    return Success;
}

/**
 * Returns the transpose of the matrix.
 */
Matrix mat_transpose(const Matrix mat) {
    if (!mat) return NULL;

    Matrix trans = mat_create(mat->cols, mat->rows);
    if (!trans) return NULL;

    for (size_t i = 0; i < mat->rows; ++i) {
        for (size_t j = 0; j < mat->cols; ++j) {
            trans->data[j][i] = mat->data[i][j];
        }
    }

    return trans;
}

/**
 * Prints the matrix in the required format:
 *   "%zu rows, %zu columns:\n"
 *   Each value in an 8-character field with 3 decimal places: "%8.3f"
 */
void mat_print(const Matrix mat, FILE *stream) {
    if (!mat || !stream) return;

    fprintf(stream, "%zu rows, %zu columns:\n", mat->rows, mat->cols);
    for (size_t i = 0; i < mat->rows; ++i) {
        for (size_t j = 0; j < mat->cols; ++j) {
            fprintf(stream, "%8.3f", mat->data[i][j]);
        }
        fputc('\n', stream);
    }
}