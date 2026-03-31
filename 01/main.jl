###
#
# BI-JUL: HW no. 1
#

"""
    binom(n, k)

Compute the binomial coefficient `n choose k`.

This function returns the number of ways to choose `k` elements from a set of `n` elements without regard to order.

If both `n` and `k` are integers of the same type, the result is computed exactly as an integer.
The implementation detects and throws an `OverflowError` if intermediate multiplications exceed
the representable range of the integer type.

# Arguments
- `n::Integer`: The total number of elements.
- `k::Integer`: The number of elements to choose.

# Returns
- `T`, the same integer type as the inputs, representing the binomial coefficient `n` choose `k`.

# Raises
- `ArgumentError` if `n < 0`, `k < 0`, or `k > n`.
- `OverflowError` if an intermediate multiplication overflows the integer type.
- `MethodError` if called with non-integer arguments (see extended method for real or complex `n`).

# Examples
```julia
binom(12, 9)
220

binom(5, -1)
ERROR: ArgumentError: Invalid arguments: n = 5, k = -1
```
"""
function binom(n::T, k::T) where {T<:Integer}
  if n < k || k < 0 || n < 0
    throw(ArgumentError("Invalid arguments: n = $n, k = $k"))
  end

  if k > (n ÷ 2)
    k = n - k
  end

  if k == n || k == 0
    return one(T)
  elseif k == 1 || n == k - 1
    return T(n)
  end

  res = one(T)
  @simd for i in 1:k
    res = Base.checked_mul(res, n - (i - 1))
    res = div(res, i)
  end

  return res
end


"""
    binom(z, k)

Compute the (generalized) binomial coefficient `n choose k` for real or complex `z`.

This method extends the binomial coefficient to non-integer `z` using the generalized formula:

    C(z, k) = z(z-1)(z-2)...(z-k+1) / k!

which is well-defined for all real or complex `z` and non-negative integer `k`.

# Arguments
- `z::Number`: The total number of elements. Can be real or complex.
- `k::Integer`: The number of elements to choose. Must be non-negative.

# Returns
- A value of the same numeric type as `z`.
- For real `z`, the result is real.
- For complex `z`, the result is complex.

# Raises
- `ArgumentError` if `k < 0`.
- `MethodError` if argument types do not match the expected pattern `(Number, Integer)`.

# Notes
- When `z` is an integer, this method defers to the integer implementation of `binom(n::Integer, k::Integer)`.
- The computation uses a direct iterative formula to avoid large factorials and to ensure numerical stability.

# Examples
```julia
binom(12.3 + 4.0im, 7)
-1932.417921909584 + 380.25832630396883im

binom(5.05, 2)
10.226249999999999

binom(5.05, -1)
ERROR: ArgumentError: Invalid arguments: z = 5.05, k = -1
```
"""
function binom(z::T, k::S) where {T<:Number,S<:Integer}
  if k < 0
    throw(ArgumentError("Invalid arguments: z = $z, k = $k"))
  end

  if k == 0
    return one(T)
  elseif k == 1
    return T(z)
  end

  res = one(z)
  @simd for i in 0:(k-1)
    res *= (z - i) / (i + 1)
  end

  return res
end
