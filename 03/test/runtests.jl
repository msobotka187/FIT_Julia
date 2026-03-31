using Definiteness
using LinearAlgebra
using Test

@testset "isPD" begin
    # non-square matrices
    @test_throws ArgumentError isPD([1 2 3; 4 5 6])
    @test_throws ArgumentError isPD([1 2; 3 4])

    # positive tests
    @test isPD([1.0 0.0; 0.0 1.0])
    @test isPD([1.0 1.0; 1.0 2.0])
    @test isPD([1//2 1//4; 1//4 3//2])
    @test isPSD(diagm([1//1, 3//1, 2//1])) 
    
    m = [1 1 1; 1 -1 1; -1 1 1]
    @test isPD(m' * m)
    
    # negative tests
    @test !isPD([0.0 0.0; 0.0 0.0])
    @test !isPD([0.0 1.0; 1.0 0.0])
    @test !isPD([0.0 0.0 1.0; 0.0 0.0 0.0; 1.0 0.0 0.0])
    @test !isPD([0//1 0//1; 0//1 1//2])
    @test !isPD([-2 0; 0 -1])
    @test !isPD([0 0; 0 0])
end

@testset "isPSD" begin
    # non-square matrices
    @test_throws ArgumentError isPSD([1 2 3; 4 5 6])
    @test_throws ArgumentError isPSD([1 2; 3 4])

    # positive tests
    @test isPSD([1 0; 0 0])
    @test isPSD([1.0 0.0; 0.0 1.0])
    @test isPSD([1.0 1.0; 1.0 2.0])
    @test isPSD([1//2 1//4; 1//4 3//2])
    @test isPSD([0.0 0.0; 0.0 0.0])
    @test isPSD([0//1 0//1; 0//1 1//2])
    @test isPSD(diagm([1//1, 0//1, 2//1])) 
    
    m = [1 1 1; 1 -1 1; -1 1 1]
    @test isPSD(m' * m)
    
    # negative tests
    @test !isPSD([0.0 1.0; 1.0 0.0])
    @test !isPSD([0.0 0.0 1.0; 0.0 0.0 0.0; 1.0 0.0 0.0])
    @test !isPSD([-2 0; 0 -1])
    @test !isPSD([-2 0; 0 0])

end

@testset "isND" begin
    # non-square matrices
    @test_throws ArgumentError isND([1 2 3; 4 5 6])
    @test_throws ArgumentError isND([1 2; 3 4])

    # positive tests
    @test isND([-1.0 0.0; 0.0 -1.0])
    @test isND([-1.0 -1.0; -1.0 -2.0])
    @test isND([-1//2 -1//4; -1//4 -3//2])
    
    m = [1 1 1; 1 -1 1; -1 1 1]
    @test isND(-m' * m)
    
    # negative tests
    @test !isND([0.0 0.0; 0.0 0.0])
    @test !isND([0.0 1.0; 1.0 0.0])
    @test !isND([0.0 0.0 1.0; 0.0 0.0 0.0; 1.0 0.0 0.0])
    @test !isND([-0//1 -0//1; -0//1 -1//2])
    @test !isND([2 0; 0 1])
    @test !isND([0 0; 0 0])
end

@testset "isNSD" begin
    # non-square matrices
    @test_throws ArgumentError isNSD([1 2 3; 4 5 6])
    @test_throws ArgumentError isNSD([1 2; 3 4])

    # positive tests
    @test isNSD([-1 0; 0 0])
    @test isNSD([-1.0 0.0; 0.0 -1.0])
    @test isNSD([-1.0 -1.0; -1.0 -2.0])
    @test isNSD([-1//2 -1//4; -1//4 -3//2])
    @test isNSD([0.0 0.0; 0.0 0.0])
    @test isNSD([0//1 0//1; 0//1 -1//2])
    
    m = [1 1 1; 1 -1 1; -1 1 1]
    @test isNSD(-m' * m)
    
    # negative tests
    @test !isNSD([0.0 -1.0; -1.0 0.0])
    @test !isNSD([0.0 0.0 1.0; 0.0 0.0 0.0; 1.0 0.0 0.0])
    @test !isNSD([0.0 0.0; 0.0 1.0])
end

@testset "isID" begin
    # non-square matrices
    @test_throws ArgumentError isID([1 2 3; 4 5 6])
    @test_throws ArgumentError isID([1 2; 3 4])

    # positive tests
    @test isID([-1 0; 0 1])
    @test isID([-1.0 0.0 0.0; 0.0 -1.0 0.0; 0.0 0.0 1.0])
    @test isID([-1.0 -1.0; -1.0 1.0])
    @test isID([0.0 1.0; 1.0 0.0])
    @test isID([0//1 0//1 1//1; 0//1 0//1 0//1; 1//1 0//1 -1//2])
    @test isID([1 1; 1 -1])

    # negative tests
    @test !isID([1.0 0.0; 0.0 1.0])
    @test !isID([0.0 0.0; 0.0 1.0])
    @test !isID([-1.0 0.0; 0.0 -1.0])
    @test !isID([0.0 0.0; 0.0 -1.0])
    @test !isID([0 0; 0 0])
end

@testset "Random" begin
    # PD
    x = rand(4)
    regular = I(4) - 2 / (x' * x) * x * x'
    m = regular * diagm([1 + 2rand() for _ in 1:4]) * inv(regular)
    @test isPD(m)
    @test isPSD(m)
    @test !isND(m)
    @test !isNSD(m)
    @test !isID(m)

    # ID
    x = rand(4)
    regular = I(4) - 2 / (x' * x) * x * x'
    m = regular * diagm([(1 + rand()) * (-1)^k for k in 1:4]) * inv(regular)
    @test isID(m)
    @test !isPD(m)
    @test !isND(m)
    @test !isPSD(m)
    @test !isNSD(m)

    # PSD
    x = rand(4)
    regular = I(4) - 2 / (x' * x) * x * x'
    m = regular * diagm([k == 1 ? 0.0 : 1 + 2rand() for k in 1:4]) * inv(regular)
    @test isPSD(m)
    @test !isPD(m)
    @test !isND(m)
    @test !isNSD(m)
    @test !isID(m)
end

@testset "Hilbert" begin
  for n in 3:15
    H = [BigFloat(1) / BigFloat(i + j - 1) for i in 1:n, j in 1:n]
    @testset "Dimension $n x $n - rational" begin
      @test isPD(H)
      @test isPSD(H)

      @test !isND(H)
      @test !isID(H)
    end
  end
end
