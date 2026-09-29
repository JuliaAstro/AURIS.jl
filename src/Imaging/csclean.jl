function predict_vis(model::AbstractMatrix{<:Real}, uv::AbstractMatrix, cell::Real)
    x = Matrix{Float64}(uv .* cell)
    p = plan_nfft(x, size(model))
    p * Matrix{ComplexF64}(model)
end

function predict_dataset_vis(v::VisibilityDataset, model::AbstractMatrix{<:Real},
                             cell::Real; chunk_samples::Int=4_000_000)
    nchan, nspw = Data.n_chan(v), Data.n_spw(v)
    nbl, nt = Data.n_baseline(v), Data.n_time(v)
    per_t = nchan * nspw * nbl
    tchunk = max(1, chunk_samples ÷ per_t)

    out = Array{ComplexF32,4}(undef, nchan, nspw, nbl, nt)
    x = Matrix{Float64}(undef, 2, per_t * tchunk)
    mimg = Matrix{ComplexF64}(model)
    for t0 in 1:tchunk:nt
        ts = t0:min(t0 + tchunk - 1, nt)
        k = 0
        for t in ts, bl in 1:nbl, s in 1:nspw, c in 1:nchan
            k += 1
            scale = v.freqs[c, s] / C_LIGHT * cell
            x[1, k] = v.uvw[1, bl, t] * scale
            x[2, k] = v.uvw[2, bl, t] * scale
        end
        xk = view(x, :, 1:k)
        mx = maximum(abs, xk)
        mx < 0.5 || throw(ArgumentError(
            "uv samples exceed the model grid Nyquist limit; use cell ≤ $(cell * 0.499 / mx)"))
        p = plan_nfft(Matrix(xk), size(model))
        mv = p * mimg
        copyto!(view(out, :, :, :, ts), reshape(mv, nchan, nspw, nbl, length(ts)))
    end
    out
end

function cs_clean(uv::AbstractMatrix, vis::AbstractVector, wt::AbstractVector;
                  npix::Int, cell::Real, gain::Real=0.1, niter::Int=2000,
                  threshold::Real=0.0, nsigma::Real=3.0,
                  noise::Union{Nothing,Real}=nothing, nmajor::Int=10,
                  major_frac::Real=0.15, chunk::Int=DEFAULT_CHUNK)
    iseven(npix) || throw(ArgumentError("npix must be even"))
    mx = uv_extent(uv) * cell
    mx < 0.5 || throw(ArgumentError(
        "uv samples exceed the grid Nyquist limit (max node $mx ≥ 0.5); " *
        "use cell ≤ $(cell * 0.499 / mx)"))

    sumwt = sum(Float64, wt)
    psf2  = grid_psf(uv, wt, cell, 2 * npix; chunk) ./ sumwt
    psf   = grid_psf(uv, wt, cell, npix; chunk) ./ sumwt
    beam  = fit_beam(psf, cell)

    model = zeros(npix, npix)
    res   = zeros(npix, npix)
    grid_adjoint!(res, uv, vis, wt, cell; chunk)
    res ./= sumwt
    total = 0
    floor0 = max(Float64(threshold),
                 nsigma * (noise === nothing ? thermal_noise(wt) : Float64(noise)))
    for _ in 1:nmajor
        peak = maximum(abs, res)
        peak <= floor0 && break
        mthr = max(floor0, major_frac * peak)
        dm, res, it = hogbom_clean(res, psf2; gain, niter = niter - total,
                                   threshold = mthr)
        it == 0 && break
        total += it
        model .+= dm
        fill!(res, 0.0)
        grid_residual!(res, model, uv, vis, wt, cell; chunk)
        res ./= sumwt
        total >= niter && break
    end
    restored = restore(model, res, beam, cell)
    (model = model, residual = res, restored = restored, beam = beam,
     iters = total)
end

thermal_noise(wt::AbstractVector) = 1 / sqrt(sum(Float64, wt))

function cs_clean_iquv(uv::AbstractMatrix, vis::AbstractMatrix, wt::AbstractVector;
                       npix::Int, cell::Real, gain::Real=0.1, niter::Int=2000,
                       threshold::Real=0.0, nsigma::Real=3.0,
                       noise::Union{Nothing,Real}=nothing, nmajor::Int=10,
                       major_frac::Real=0.15, chunk::Int=DEFAULT_CHUNK)
    iseven(npix) || throw(ArgumentError("npix must be even"))
    size(vis, 1) == 4 ||
        throw(DimensionMismatch("vis must be 4×M (I, Q, U, V); got $(size(vis))"))
    mx = uv_extent(uv) * cell
    mx < 0.5 || throw(ArgumentError(
        "uv samples exceed the grid Nyquist limit (max node $mx ≥ 0.5); " *
        "use cell ≤ $(cell * 0.499 / mx)"))

    sumwt = sum(Float64, wt)
    psf2  = grid_psf(uv, wt, cell, 2 * npix; chunk) ./ sumwt
    psf   = grid_psf(uv, wt, cell, npix; chunk) ./ sumwt
    beam  = fit_beam(psf, cell)

    res = zeros(npix, npix, 4)
    grid_adjoint!(res, uv, vis, wt, cell; chunk)
    res ./= sumwt
    model = [zeros(npix, npix) for _ in 1:4]
    iters = zeros(Int, 4)

    "Regrid the residual of the current model — one pass over the samples, no buffer."
    function remajor!()
        fill!(res, 0.0)
        grid_residual!(res, model, uv, vis, wt, cell; chunk)
        res ./= sumwt
    end

    σ = noise === nothing ? thermal_noise(wt) : Float64(noise)
    floor0 = max(Float64(threshold), nsigma * σ)

    for _ in 1:nmajor
        did = 0
        for k in (1, 4)                       # I and V, independently
            rk = view(res, :, :, k)
            peak = maximum(abs, rk)
            peak <= floor0 && continue
            dm, r, it = hogbom_clean(rk, psf2; gain,
                                     niter = niter - iters[k],
                                     threshold = max(floor0, major_frac * peak))
            it == 0 && continue
            iters[k] += it; model[k] .+= dm; res[:, :, k] .= r; did += it
        end
        ppeak = maximum(hypot.(view(res, :, :, 2), view(res, :, :, 3)))
        if ppeak > floor0                     # Q and U, jointly
            mq, mu, rq, ru, it = hogbom_clean_qu(
                view(res, :, :, 2), view(res, :, :, 3), psf2; gain,
                niter = niter - max(iters[2], iters[3]),
                threshold = max(floor0, major_frac * ppeak))
            if it > 0
                iters[2] += it; iters[3] += it
                model[2] .+= mq; model[3] .+= mu
                res[:, :, 2] .= rq; res[:, :, 3] .= ru
                did += it
            end
        end
        did == 0 && break
        remajor!()
        all(iters[k] >= niter for k in 1:4) && break
    end

    restored = cat((restore(model[k], view(res, :, :, k), beam, cell) for k in 1:4)...;
                   dims = 3)
    (model = cat(model...; dims = 3), residual = copy(res),
     restored = restored, beam = beam, iters = iters, cell = Float64(cell))
end
