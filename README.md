# Intermediate Linear Algebra Practice Problems

## About the Book

There are many excellent textbooks on linear algebra. However, relatively few
contain a large collection of problems specifically designed to be solved in a
time-constrained examination environment.

The primary objective of this project is to bridge that gap by providing a
comprehensive collection of linear algebra problems suitable for students taking
200- and 300-level undergraduate linear algebra courses.

Most problems are intended to be solved within approximately ten to fifteen minutes by
a student who has adequately understood the relevant concepts. Some problems
are considerably more challenging, and students should not be discouraged if
they require additional time to solve them.

Every problem is accompanied by a detailed solution, with particular emphasis
on mathematical reasoning, intermediate algebraic steps, and alternative
solution methods whenever appropriate.

## Read the Book

[Download the complete book in PDF format](main.pdf)

## Topics Covered

The book currently contains 27 problem sets covering a wide range of topics,
including:

- Systems of linear equations
- Matrix algebra and inverses
- Determinants and adjugate matrices
- Vector spaces and subspaces
- Linear independence, span, basis, and dimension
- Rank and nullity
- Linear transformations
- Change of basis and matrix representations
- Eigenvalues and eigenvectors
- Similarity and diagonalization
- Orthogonality and orthogonal complements
- Gram–Schmidt orthogonalization
- QR decomposition
- Orthogonal projections
- Least-squares approximations
- Symmetric matrices and the spectral theorem
- Quadratic forms and positive definiteness
- Polynomial vector spaces
- Matrix powers
- Geometric applications of linear algebra
- True-or-false questions with proofs and counterexamples

The collection includes both computational and theoretical problems drawn
from various sources, including past university examinations.

## Generating Your Own Practice Problems

One of the distinctive features of this book is its introductory chapter on
the mathematical principles behind automatic problem generation.

Rather than repeatedly solving the same numerical problems, students can use
the accompanying MATLAB programs to generate new problems with prescribed
mathematical properties.

The chapter discusses techniques for constructing:

- Integer matrices with prescribed determinants
- Unimodular matrices
- Matrices with prescribed rank and null spaces
- Consistent systems of linear equations
- Orthogonal and skew-symmetric matrices
- Matrices with prescribed spectral properties
- Leontief input–output models
- Other structured matrix problems

The mathematical reasoning behind these constructions is explained so that
students can understand how the algorithms work, rather than simply treating
the programs as black boxes.

This material may also be useful to instructors who wish to generate
different versions of quizzes, assignments, and examinations.

## Repository Contents

| File or Directory | Description |
|---|---|
| `main.pdf` | Compiled version of the book |
| `main.tex` | Main LaTeX document |
| `chapter0.tex` | Mathematical methods for generating practice problems |
| `chapter1.tex` – `chapter27.tex` | Problem sets with detailed solutions |
| `introduction.tex` | Introduction to the book |
| `appendix.tex` | MATLAB implementations and supporting code |
| `cover.tex` | Front cover of the book |
| `backcover.tex` | Back cover of the book |
| `MakeMatrix.m` | MATLAB problem-generation utilities |
| `practice_chapter0.m` | Examples and practice exercises |
| `test_MakeMatrix.m` | Tests for the matrix-generation routines |
| `MakeMatrix/` | Supporting MATLAB files |

## Compiling the Book

The complete LaTeX source code is included in this repository.

Clone the repository using:

```bash
git clone https://github.com/biajid/Intermediate-Linear-Algebra-Practice-Problem.git
```

Navigate to the project directory:

```bash
cd Intermediate-Linear-Algebra-Practice-Problem
```

Compile the book using:

```bash
latexmk -pdf main.tex
```

Alternatively, open `main.tex` in Visual Studio Code with the LaTeX Workshop
extension installed and compile the document from there.

## A Note to Students

Linear algebra is not merely a collection of computational techniques.
It provides a mathematical language for understanding problems across
mathematics, physics, computer science, engineering, economics, statistics,
and many other disciplines.

Students are encouraged to attempt each problem independently before
consulting its solution. Do not simply memorize the computational steps.

Instead, try to understand why a particular method works, whether an
alternative method exists, and how the underlying mathematical ideas
can be applied to other problems.

If you find a problem difficult, do not be disheartened. Struggling with
a mathematical problem is a natural and valuable part of learning mathematics.

## Contributions and Feedback

This book is an ongoing educational project.

If you find this collection useful, please share it with your friends,
classmates, and anyone studying linear algebra.

Students and instructors are also encouraged to contribute suitable problems
from past examinations.
We hope to incorporate more problems and detailed solutions in future versions
of the book.

Corrections, alternative solutions, suggestions, and MATLAB implementations
are also welcome.

## Contact

**Biajid Chowdhury**  
New Jersey Institute of Technology (NJIT)  
Email: [bec24@njit.edu](mailto:bec24@njit.edu)

## Acknowledgments

I would like to acknowledge the mathematicians, instructors, textbook authors,
and educators whose problems and teaching materials have contributed to
this collection.

This project is intended to make the study of linear algebra more accessible
and to help students develop both computational proficiency and a deeper
understanding of the subject.

---

*Mathematics is best learned not merely by reading it, but by doing it.*
