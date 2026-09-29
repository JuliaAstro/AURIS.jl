const DEFAULT_CHUNK = 4_000_000

chunk_ranges(M::Int, chunk::Int) = Iterators.partition(1:M, max(chunk, 1))

function grid_adjoint!(img::AbstractArray{Float64}, uv::AbstractMatrix,
                       vals::AbstractVecOrMat, wt::AbstractVector, cell::Real;
                       chunk::Int=DEFAULT_CHUNK)
    npix = size(img, 1)
    nrow = vals isa AbstractMatrix ? size(vals, 1) : 1
    buf  = Vector{ComplexF64}(undef, 0)
    for r in chunk_ranges(length(wt), chunk)
        x = Matrix{Float64}(view(uv, 1:2, r) .* cell)
        p = plan_nfft(x, (npix, npix))
        resize!(buf, length(r))
        for k in 1:nrow
            @inbounds for (i, j) in enumerate(r)
                buf[i] = wt[j] * (vals isa AbstractMatrix ? vals[k, j] : vals[j])
            end
            plane = nrow == 1 ? view(img, :, :) : view(img, :, :, k)
            plane .+= real.(adjoint(p) * buf)
        end
    end
    img
end

function grid_psf(uv::AbstractMatrix, wt::AbstractVector, cell::Real, npix::Int;
                  chunk::Int=DEFAULT_CHUNK)
    psf = zeros(npix, npix)
    grid_adjoint!(psf, uv, ones(ComplexF64, length(wt)), wt, cell; chunk)
    psf
end

function grid_residual!(img::AbstractArray{Float64},
                        models::AbstractVector{<:AbstractMatrix},
                        uv::AbstractMatrix, vals::AbstractMatrix,
                        wt::AbstractVector, cell::Real; chunk::Int=DEFAULT_CHUNK)
    npix = size(img, 1)
    cmod = [Matrix{ComplexF64}(m) for m in models]
    buf  = Vector{ComplexF64}(undef, 0)
    for r in chunk_ranges(length(wt), chunk)
        x = Matrix{Float64}(view(uv, 1:2, r) .* cell)
        p = plan_nfft(x, (npix, npix))
        resize!(buf, length(r))
        for k in eachindex(cmod)
            mv = p * cmod[k]
            @inbounds for (i, j) in enumerate(r)
                buf[i] = wt[j] * (vals[k, j] - mv[i])
            end
            view(img, :, :, k) .+= real.(adjoint(p) * buf)
        end
    end
    img
end

grid_residual!(img::AbstractMatrix, model::AbstractMatrix, uv::AbstractMatrix,
               vals::AbstractVector, wt::AbstractVector, cell::Real;
               chunk::Int=DEFAULT_CHUNK) =
    (grid_residual!(reshape(img, size(img, 1), size(img, 2), 1), [model], uv,
                    reshape(vals, 1, :), wt, cell; chunk); img)

function degrid_subtract!(out::AbstractMatrix{ComplexF64},
                          models::AbstractVector{<:AbstractMatrix},
                          uv::AbstractMatrix, vals::AbstractMatrix, cell::Real;
                          chunk::Int=DEFAULT_CHUNK)
    npix = size(models[1], 1)
    cmod = [Matrix{ComplexF64}(m) for m in models]
    for r in chunk_ranges(size(vals, 2), chunk)
        x = Matrix{Float64}(view(uv, 1:2, r) .* cell)
        p = plan_nfft(x, (npix, npix))
        for k in eachindex(cmod)
            mv = p * cmod[k]
            @inbounds for (i, j) in enumerate(r)
                out[k, j] = vals[k, j] - mv[i]
            end
        end
    end
    out
end

function uv_extent(uv::AbstractMatrix)
    m = 0.0
    @inbounds for j in axes(uv, 2), i in 1:min(2, size(uv, 1))
        a = abs(Float64(uv[i, j]))
        a > m && (m = a)
    end
    m
end
