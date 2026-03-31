module Definiteness

# Dependencies
using LinearAlgebra
using GeneralLinearAlgebra

export isPD, isPSD, isND, isNSD, isID

# Define a union for types that support exact arithmetic
const ExactReal = Union{Integer, Rational}

# --- Internal functions ---

"""
    checkSymmetry(M::Matrix{T}) -> Bool

Checks if the matrix `M` is symmetric.

# Behavior
* **Float (`AbstractFloat`):** Checks approximate equality using `isapprox` with a tolerance of `sqrt(eps(T))`.
* **Exact (`Integer`, `Rational`):** Checks exact equality (`==`).

# Time Complexity
O(N^2 / 2) - Iterates only through the upper triangle.
"""
function checkSymmetry(M::Matrix{T})::Bool where { T <: AbstractFloat }
  m, n  = size(M)
  if m != n
    return false # Not a square matrix
  end

  @inbounds for i in 1:n
    for j in (i + 1):n
      if !isapprox(M[i, j], M[j, i], atol=sqrt(eps(T)))  # M[i, j] != M[j, i] approx precision
        return false # Not symmetric
      end
    end
  end

  return true # Symmetric
end

function checkSymmetry(M::Matrix{T})::Bool where { T <: ExactReal }
  m, n  = size(M)
  if m != n
    return false # Not a square matrix
  end

  @inbounds for i in 1:n
    for j in (i + 1):n
      if M[i, j] != M[j, i]
        return false # Not symmetric
      end
    end
  end

  return true # Symmetric
end

"""
    getEigenValues(M::Matrix{T}) -> Vector{Float64}

Computes the eigenvalues of `M`.
Assumes `M` is symmetric.

# Polishing
Numerical eigenvalue solvers (like LAPACK) introduce small floating-point noise even for exact inputs.
This function snaps values close to zero (within `sqrt(eps)`) to exactly `0.0` to ensure correct definiteness classification.
"""
function getEigenValues(M::Matrix{T})::Vector{Float64} where { T <: AbstractFloat }
  # Symmetry is checked before matrix M is passed as argument (maybe not the best design but whatever)
  eigenvalues = eigvals(Symmetric(M))

  # Convert to Real values since symmetric matrix has all eigenvalues Real:
  #     https://courses.fit.cvut.cz/BI-LA1/@master/textbook/sec-zajimavosti-kap7.html#spektrum-symetricke-matice  :kleprlaska: :)
  eigenvalues = real.(eigenvalues)

  # Adaptive tolerance
  n = size(M, 1)
  tol = n * eps(T) * norm(M, Inf)

  # Check for each eigenval if it is approximately equal to 0 and if so, change to true zero
  eigenvalues = [abs(λ) < tol ? 0.0 : λ for λ in eigenvalues]

  return eigenvalues
end


function getEigenValues(M::Matrix{T})::Vector{Float64} where { T <: ExactReal }
  # Symmetry is checked before matrix M is passed as argument (maybe not the best design but whatever)
  eigenvalues = eigvals(Symmetric(M))

  # Convert to Real values since symmetric matrix has all eigenvalues Real:
  #     https://courses.fit.cvut.cz/BI-LA1/@master/textbook/sec-zajimavosti-kap7.html#spektrum-symetricke-matice  :kleprlaska: :)
  eigenvalues = real.(eigenvalues)

  return eigenvalues
end

"""
    decideDefiniteness(M::Matrix{T}) -> Vector{Bool}

Analyzes the matrix `M` and returns a boolean vector indicating which properties hold:
Index 1: PD  (Positive Definite)
Index 2: PSD (Positive Semi-Definite)
Index 3: ND  (Negative Definite)
Index 4: NSD (Negative Semi-Definite)
Index 5: ID  (Indefinite)

Throws an `ArgumentError` if `M` is not symmetric.
"""
function decideDefiniteness(M::Matrix{T}; checkSymmetry = true)::Vector{Bool} where { T <: Real }
  checkSymmetry && !checkSymmetry(M) && throw(ArgumentError("Matrix is not symmetric"))

  # Get eigenvalues
  eigenvalues = getEigenValues(M)

  PD, PSD, ND, NSD, ID = 1, 2, 3, 4, 5
  defs = [false, false, false, false, false]

  has_pos  = any(λ -> λ > 0,  eigenvalues)
  has_neg  = any(λ -> λ < 0,  eigenvalues)
  has_zero = any(λ -> λ == 0, eigenvalues)


  # Both positive and negative => M is ID
  if has_pos && has_neg
    defs[ID] = true

    # All zeros => M is PSD and NSD
  elseif !has_pos && !has_neg
    defs[PSD] = true
    defs[NSD] = true

    # All non-negative => M is PSD
  elseif has_pos && !has_neg
    defs[PSD] = true

    # If all positive => M is also PD
    if !has_zero
      defs[PD] = true
    end

    # All non-positive => M is NSD
  elseif has_neg && !has_pos
    defs[NSD] = true

    # If all negative => M is ND
    if !has_zero
      defs[ND] = true
    end
  end

  return defs
end

"""
    sylvesterCriterion(M::Matrix{T}) -> Bool

Ověřuje pozitivní definitnost matice pomocí Sylvesterova kritéria:
Matice je PD právě tehdy, když jsou determinanty všech jejích 
hlavních minorů (submatrix od [1,1] do [k,k]) striktně kladné.

Tato metoda je vhodná zejména pro typy `Rational`, kde je výpočet přesný.
"""
function sylvesterCriterion(M::Matrix{T})::Bool where { T <: Real }
  !checkSymmetry(M) && throw(ArgumentError("Matrix is not symmetric"))

  @inbounds for k in 1:n
    sub_M = M[1:k, 1:k]

    if det(sub_M) <= zero(T)
      return false
    end
  end
  return true # All subdeterminants are positive => PD
end

# --- Exported functions ---

"""
    isPD(M::Matrix{T}) -> Bool

Returns true if the matrix `M` is **Positive Definite** (all eigenvalues > 0).
Throws `ArgumentError` if `M` is not symmetric.
"""
function isPD(M::Matrix{T})::Bool where { T <: Real }
  # Try Sylvestr
  return sylvesterCriterion(M)
end

"""
    isPSD(M::Matrix{T}) -> Bool

Returns true if the matrix `M` is **Positive Semi-Definite** (all eigenvalues ≥ 0).
Throws `ArgumentError` if `M` is not symmetric.
"""
function isPSD(M::Matrix{T})::Bool where { T <: Real }
  return decideDefiniteness(M)[2]
end

"""
    isND(M::Matrix{T}) -> Bool

Returns true if the matrix `M` is **Negative Definite** (all eigenvalues < 0).
Throws `ArgumentError` if `M` is not symmetric.
"""
function isND(M::Matrix{T})::Bool where { T <: Real }
  return decideDefiniteness(M)[3]
end

"""
    isNSD(M::Matrix{T}) -> Bool

Returns true if the matrix `M` is **Negative Semi-Definite** (all eigenvalues ≤ 0).
Throws `ArgumentError` if `M` is not symmetric.
"""
function isNSD(M::Matrix{T})::Bool where { T <: Real }
  return decideDefiniteness(M)[4]
end

"""
    isID(M::Matrix{T}) -> Bool

Returns true if the matrix `M` is **Indefinite** (has both positive and negative eigenvalues).
Throws `ArgumentError` if `M` is not symmetric.

# Optimization
Performs an O(N) check on the diagonal first. If the diagonal contains both positive and negative values, returns `true` immediately without computing eigenvalues.
* **Float:** Checks against `sqrt(eps(T))` tolerance.
* **Exact:** Checks against strict 0.
"""
function isID(M::Matrix{T})::Bool where { T <: AbstractFloat }
  # Positive and Negative numbers on diagonal => M is ID
  has_pos = false
  has_neg = false
  tol = sqrt(eps(T))

  # Check each number on diagonal
  for i in 1:size(M, 1)
    val = M[i, i]
    if val > tol
      has_pos = true
    elseif val < -tol
      has_neg = true
    end

    if has_pos && has_neg
      return true
    end
  end

  # +/- only implies M is ID, we need to check for eigenvalues otherwise
  return decideDefiniteness(M)[5]
end

function isID(M::Matrix{T})::Bool where { T <: ExactReal }
  # Positive and Negative numbers on diagonal => M is ID
  has_pos = false
  has_neg = false

  # Check each number on diagonal
  for i in 1:size(M, 1)
    val = M[i, i]
    if val > 0
      has_pos = true
    elseif val < 0
      has_neg = true
    end

    if has_pos && has_neg
      return true
    end
  end

  # +/- only implies M is ID, we need to check for eigenvalues otherwise
  return decideDefiniteness(M)[5]
end

end # module
