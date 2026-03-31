using Makie, CairoMakie, LaTeXStrings, Colors, LinearAlgebra

"""

    Newton(f, df, re_min, re_max, im_min, im_max)

Newton fractal of `f` with derivative `df`.

"""
mutable struct Newton{T <: AbstractFloat}
  # the function
  f::Function
  df::Function

  # the grid
  re_min::T
  re_max::T
  re_step::T
  im_min::T
  im_max::T
  im_step::T
  width::Int64
  height::Int64

  # products of computation
  data::Matrix{Complex{T}}
  iterations::Matrix{Int64}
  roots::Matrix{Int64}
  roots_list::Vector{Complex{T}}

  function Newton(
      f::Function, df::Function, 
      re_min::T, re_max::T, im_min::T, im_max::T;
      width::Int64=500, height::Int64=500
    ) where {T <: AbstractFloat}
    (re_min >= re_max || im_min >= im_max || width < 2 || height < 2) &&
    throw(ArgumentError("Invalid Arguments"))

    step_r::T = (re_max - re_min) / (width - 1)
    step_i::T = (im_max - im_min) / (height - 1)

    data       = fill(complex(NaN, NaN), (width, height))
    iterations = fill(0, (width, height))
    roots      = fill(0, (width, height))
    roots_list = Complex{T}[]

    return new{T}(f, df, re_min, re_max, step_r, im_min, im_max, step_i, width, height, data, iterations, roots, roots_list)
  end
end

import Base.show

function show(io::IO, nt::Newton{T}) where {T <: AbstractFloat}
  compute!(nt)
  show(nt)
  return nothing
end

"""
Tries to append to vector roots_list, check for duplicites with isapprox
"""
function addToVector!(nt::Newton{T}, z::Complex{T}; atol=sqrt(eps(abs(one(T))))) where {T <: AbstractFloat}
  # Different approx for 0
  if norm(z) <= atol
    for root in nt.roots_list
      if root == zero(Complex{T})
        return nt.roots_list
      end
    end

    push!(nt.roots_list, zero(Complex{T}))
    return nt.roots_list
  end

  # Approx for non-zero roots
  for root in nt.roots_list
    if isapprox(z, root; atol=atol)
      return nt.roots_list
    end
  end

  push!(nt.roots_list, z)
  return nt.roots_list
end

"""
Finds index of approx `z` inside `roots_list`
"""
function findIndex(nt::Newton{T}, z::Complex{T}; atol=sqrt(eps(abs(one(T))))) where {T <: AbstractFloat}
  for index in eachindex(nt.roots_list)
    if isapprox(z, nt.roots_list[index]; atol=atol)
      return index
    end
  end
  return 0 # No index found (something's wrong)
end

"""
Attempt to find an approximate limit point of the recursive sequence defined
by the Newton method.
"""
function newton(f::Function, df::Function, z::S; maxiter=1_000, atol=sqrt(eps(abs(one(S))))) where {S <: Complex}
  curr::S = z
  prev::S = z
  iters::Int64 = 0

  for t in 1:maxiter
    iters += 1
    prev = curr
    try
      curr = curr - f(curr) / df(curr)
    catch
      return (S(NaN), 0)
    end

    (isnan(curr) || isinf(curr)) && return (S(NaN), 0) # Overflow
    isapprox(curr, prev; atol=atol) && return (curr, iters) # Converging
  end
  return (S(NaN), maxiter) # Exceeded maxiter
end

"""
Compute the actual data needed to visualize the Newton fractal.
"""
function compute!(nt::Newton{T}; maxiter=1_000, atol=sqrt(eps(abs(one(T))))) where {T <: AbstractFloat}  
  @inbounds for j in 1:nt.height
    @inbounds for i in 1:nt.width
      x = nt.re_min + nt.re_step * (i - 1)
      y = nt.im_min + nt.im_step * (j - 1)
      start = complex(x, y)
      z, nt.iterations[i, j] = newton(nt.f, nt.df, start; maxiter=maxiter, atol=atol)
      nt.data[i, j] = z

      if !isnan(nt.data[i, j])
        addToVector!(nt, z; atol) # Add new root to the vector
        nt.roots[i, j] = findIndex(nt, z; atol) # Add rootIndex to roots
      end
    end
  end
end

"""
Creates Image with HSV color coding
"""
function getImage(nt::Newton{T}; max_iter=1_000) where {T <: AbstractFloat}
  nroots = length(nt.roots_list)
  root_hues = range(0, stop=360, length=nroots+1)[1:end-1]

  min = minimum(nt.iterations)
  max = maximum(nt.iterations) != max_iter ? # Ignore max_iter
  maximum(nt.iterations) :
  sort(unique(nt.iterations), rev=true)[2]

  # sort of "Exponential" normalization - gather faster around 1.0 for less saturated graph
  γ = 0.2
  norm_iter(x) = max > min ? ((x - min) / (max - min))^γ : 1.0

  img_hsv = [
             HSV(
                 nt.roots[i, j] == 0 ? 0.0 : root_hues[nt.roots[i, j]],
                 nt.iterations[i, j] != max_iter ? norm_iter(nt.iterations[i, j]) : 0.0,
                 nt.iterations[i, j] != 0 ? 1.0 : 0.17 # Make overflow different
                ) for j in 1:nt.height, i in 1:nt.width
            ]

  return img_hsv
end

"""
Helper function to calculate zoomed in/out bounds

0.0 < zoom < 1.0 zooms out
zoom = 1.0 does nothing
zoom > 1.0 zooms in
"""
function scaleBounds(nt::Newton{T}, zoom::Float64, center::Complex) where {T <: AbstractFloat}
  @assert zoom > 0.0 "zoom must be > 0.0"

  re_min, re_max, im_min, im_max = nt.re_min, nt.re_max, nt.im_min, nt.im_max

  # current width/height
  w = re_max - re_min
  h = im_max - im_min

  # new width/height after zoom
  nw = w / zoom
  nh = h / zoom

  cx = real(center)
  cy = -imag(center)

  # Start symmetric around center
  new_re_min = cx - nw/2
  new_re_max = cx + nw/2
  new_im_min = cy - nh/2
  new_im_max = cy + nh/2

  return new_re_min, new_re_max, new_im_min, new_im_max
end

"""
    show(nt::Newton{T}; markers=true, marker_color=:white, zoom=1.0, zoom_center=nothing, 
         zoom_atol=sqrt(eps(abs(one(T)))), max_iter=1000) where {T <: AbstractFloat}

Display a Newton fractal, optionally with a zoomed in/out view.

# Arguments
- `nt::Newton{T}`: A `Newton` fractal object containing the function `f`, its derivative `df`, 
  the computed fractal grid, and the list of roots.
- `markers::Bool=true`: If `true`, overlay markers at the positions of known roots.
- `marker_color`: Color of the root markers (default is `:white`).
- `zoom::Float64=1.0`: Zoom factor for a magnified view of the fractal. A value of `1.0` displays 
  only the original fractal without zoom.
- `zoom_center::Union{Complex{T}, Nothing}=nothing`: The center of the zoomed region. If `nothing`, 
  defaults to the center of the `nt::Newton{T}` domain.
- `zoom_atol`: Absolute tolerance used in Newton iteration for the zoomed computation. Default is 
  `sqrt(eps(abs(one(T))))`.
- `max_iter::Int64=1000`: Maximum number of Newton iterations to perform in the zoomed region.

# Behavior
- Displays a figure with one or two panels:
  1. **Original fractal** (always shown on the left).
  2. **Zoomed view of fractal** (on the right) if zoom > 1.0 plots the zoomed-in section in `original fractal`.
- Optionally overlays markers for known roots on both views.
- Uses `heatmap` for rendering the fractal and `scatter` for root markers.

# Example
```julia
nt = Newton(sin, cos, π/2 - 0.25, π/2 + 0.25, -0.25, 0.25, width=1000, height=1000)
compute!(nt)
show(nt, zoom=10.0, zoom_center=0.5 + 0.0im)
```
"""

function show(nt::Newton{T};
    markers::Bool = true,
    marker_color = :white,
    zoom::Float64 = 1.0,
    zoom_center::Union{Complex{T}, Nothing} = nothing,
    zoom_atol = sqrt(eps(abs(one(T)))),
    max_iter::Int64 = 1000
  ) where {T <: AbstractFloat}
  if zoom_center == nothing
    zoom_center = (nt.re_min + nt.re_max)/2 + (nt.im_min + nt.im_max)/2*im
  end

  re_min, re_max = nt.re_min, nt.re_max
  im_min, im_max = nt.im_min, nt.im_max
  width, height = nt.width, nt.height

  z_re_min, z_re_max = re_min, re_max
  z_im_min, z_im_max = im_min, im_max

  orig_re = LinRange(re_min, re_max, width)
  orig_im = LinRange(im_min, im_max, height)
  orig_img = getImage(nt; max_iter)

  fig = Figure(size = zoom == 1.0 ? (500, 500) : (1000, 500))

  # LEFT: ORIGINAL IMAGE
  ax1 = Axis(fig[1,1],
             limits = ((re_min, re_max), (im_min, im_max)),
             title = zoom == 1.0 ? L"Newton~Fractal" : L"Original~Fractal",
             xlabel=L"Re", ylabel=L"Im"
            )
  ax1.ylabelrotation = 0
  heatmap!(ax1, orig_re, orig_im, reverse(orig_img', dims=2))

  # ROOT MARKERS
  xs = real.(nt.roots_list)
  ys = imag.(nt.roots_list)
  if markers
    scatter!(ax1, xs, ys; color=marker_color, markersize=5)
  end


  if zoom == 1.0
    display(fig) # No zoom - display only the original
    return
  end


  # RIGHT: ZOOMED IN IMAGE
  z_re_min, z_re_max, z_im_min, z_im_max =
  scaleBounds(nt, zoom, zoom_center)

  zoom_re = LinRange(z_re_min, z_re_max, width)
  zoom_im = LinRange(z_im_min, z_im_max, height)

  ax2 = Axis(fig[1,2],
             limits = ((z_re_min, z_re_max), (z_im_min, z_im_max)),
             title = L"Zoomed~View",
             xlabel=L"Re", ylabel=L"Im"
            )
  ax2.ylabelrotation = 0

  z_nt = Newton(nt.f, nt.df, z_re_min, z_re_max, z_im_min, z_im_max; width, height)
  z_nt.roots_list = nt.roots_list
  compute!(z_nt; maxiter=max_iter, atol=zoom_atol)

  zoom_img = getImage(z_nt; max_iter)

  heatmap!(ax2, zoom_re, zoom_im, reverse(zoom_img', dims=2))
  if markers
    scatter!(ax2, xs, ys; color=marker_color, markersize=5)
  end


  # DRAW ZOOM RECT (if zoom > 1)
  if zoom > 1.0
    poly_x = [z_re_min, z_re_max, z_re_max, z_re_min, z_re_min]
    poly_y = [z_im_min, z_im_min, z_im_max, z_im_max, z_im_min] .* (-1) # Complex conjugates

    lines!(ax1, poly_x, poly_y; color=:white, linewidth=2)  # Zoom Rectangle 
  end
  display(fig)
end

#=
Jupyter Notebook Cells:

nt = Newton(z -> z^3 - 1, z -> 3 * z^2, -2.0, 2.0, -2.0, 2.0; width=1000, height=1000)
compute!(nt)
show(nt; zoom=10.0, zoom_center=0.5+0.5im);

nt = Newton(z -> z^4 - 1, z -> 4 * z^3, -1.0, 1.0, -1.0, 1.0, width=1000, height=1000)
compute!(nt)
show(nt; zoom=10.0, zoom_center=0.5-0.5im);

nt = Newton(sin, cos, 0.0, float(π), -1.0, 1.0, width=1000, height=1000)
nt

nt = Newton(sin, cos, π/2 - 0.25, π/2 + 0.25, -0.25, 0.25, width=1000, height=1000)
compute!(nt)
show(nt, zoom=40.0);

nt = Newton(
z -> sin(z)*z^2 - 1,
z -> cos(z)*z^2 + 2z*sin(z),
-0.5, 0.5,
-0.5, 0.5,
width=1000, height=1000
)
compute!(nt)
show(nt, zoom = 20.0);

nt = Newton(
z -> sin(z)*z^3 - 1,
z -> cos(z)*z^3 + (3z^2)*sin(z),
-0.5, 0.5,
-0.5, 0.5,
width=1000, height=1000
)
compute!(nt)
show(nt, zoom = 5.0);

nt = Newton(
z -> z^8 - 6z^3 + sin(z^2) - cos(z) + 1,
z -> 8z^7 - 18z^2 + 2z*cos(z) + sin(z),
-10., 10.,
-10., 10.,
width=1000, height=1000
)
compute!(nt)
show(nt, zoom = 20.0, zoom_center=-float(π)+0.5 + (float(π)-0.5)*im);

nt = Newton(
z -> z^6 + z^3 - 1,
z -> 6z^5 + 3z^2,
-10., 10.,
-10., 10.,
width=1000, height=1000
)
compute!(nt)
show(nt, zoom=10.0);
=#
