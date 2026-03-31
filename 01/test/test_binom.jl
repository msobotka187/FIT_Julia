###
#
# Tests of the `binom` function
#

@testset "$(rpad("Errors: wrong types and values", TITLE_WIDTH))" begin
    @test_throws MethodError binom("a", "b")
    @test_throws MethodError binom([1, 2], 5)
    @test_throws ArgumentError binom(42, -1)
    @test_throws ArgumentError binom(42, 45)
    @test_throws ArgumentError binom(42, -5)
    @test_throws ArgumentError binom(4.2, -5)
end

@testset "$(rpad("Errors: integer overflow", TITLE_WIDTH))" begin
    @test_throws OverflowError binom(351, 253)
end

@testset "$(rpad("Types: integer arguments", TITLE_WIDTH))" begin
  @test isa(binom(1, 1), Int64)
  @test isa(binom(big"1", big"1"), BigInt)
  @test isa(binom(UInt64(1), UInt64(1)), UInt64)
  @test isa(binom(UInt32(1), UInt32(1)), UInt32)
end

@testset "$(rpad("Types: complex/real arguments", TITLE_WIDTH))" begin
  @test isa(binom(2.2, 4), Float64)
  @test isa(binom(Float32(2), Int32(1)), Float32)
  @test isa(binom(big"3.3", 5), BigFloat)
  @test isa(binom(big"5.54321", big"10"), BigFloat)
  @test isa(binom(2.3 + 4.1im, 12), ComplexF64)
end

@testset "$(rpad("Values: integer arguments", TITLE_WIDTH))" begin
  @test binom(1, 0) == 1
  @test binom(123, 1) == 123
  @test binom(123, 122) == 123
  @test binom(123, 123) == 1
  @test binom(33, 21) == 354817320
  @test binom(UInt32(3), UInt32(2)) == UInt32(3)
end

@testset "$(rpad("Values: complex/real arguments", TITLE_WIDTH))" begin
  @test isapprox(binom(351.0, 253), 8.89470796449241e88)
  @test isapprox(binom(123.456, 89), 4.448327068925466e30)
  @test isapprox(binom(10.1 + 2.3im, 5), 49.215843000000035 + 328.2651156666666im)
  @test isapprox(binom(big"12.2" - big"13.1" * im, 5), -big"1564.919011499999999999999999999999999999999999999999999999999999999999999999953" + big"10443.97433408333333333333333333333333333333333333333333333333333333333333333335" * im)
  @test isapprox(binom(prevfloat(typemax(Float64)), 2), Inf)
end

