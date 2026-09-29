const C_LIGHT = 299_792_458.0   # m/s

chan_groups(nchan::Int, w::Int) =
    w <= 1 ? [c:c for c in 1:nchan] :
             [c:min(c + w - 1, nchan) for c in 1:w:nchan]

function smearing_chanavg(freq::Real, chan_width::Real, uv_max::Real;
                          npix::Int, cell::Real, tol::Real=0.02, nchan::Int=typemax(Int))
    β = sqrt(6 * tol) / π
    beams = npix * cell * uv_max              # field half-width in synthesised beams
    (beams > 0 && chan_width > 0) || return 1
    clamp(floor(Int, freq * β / beams / chan_width), 1, nchan)
end

smearing_chanavg(v::VisibilityDataset, uv_max::Real; kwargs...) =
    smearing_chanavg(median(v.freqs), median(v.chan_width), uv_max;
                     nchan = Data.n_chan(v), kwargs...)

function uvw_samples(v::VisibilityDataset; time_stride::Int=1, chan_stride::Int=1,
                     chanavg::Int=1)
    M = count_samples(v, chanavg, time_stride, chan_stride, false)
    uvw = Matrix{Float64}(undef, 3, M)
    vis = Vector{ComplexF64}(undef, M)
    wt  = Vector{Float64}(undef, M)
    n = uvw_samples!(uvw, vis, wt, 0, v; time_stride, chan_stride, chanavg)
    view(uvw, :, 1:n), view(vis, 1:n), view(wt, 1:n)
end

function uv_samples(v::VisibilityDataset; kw...)
    uvw, vis, wt = uvw_samples(v; kw...)
    uvw[1:2, :], vis, wt
end

nyquist_cell(uv::AbstractMatrix) = 1 / (2 * maximum(abs, uv))

function dirty_image(uv::AbstractMatrix, vis::AbstractVector, wt::AbstractVector;
                     npix::Int=256, cell::Real=nyquist_cell(uv) / 3)
    iseven(npix) || throw(ArgumentError("npix must be even"))
    x = Matrix{Float64}(uv .* cell)             
    mx = maximum(abs, x)
    mx < 0.5 || throw(ArgumentError(
        "uv samples exceed the grid Nyquist limit (max node $mx ≥ 0.5); " *
        "use cell ≤ $(cell * 0.499 / mx)"))

    p     = plan_nfft(x, (npix, npix))
    sumwt = sum(wt)
    img   = real.(adjoint(p) * Vector{ComplexF64}(wt .* vis)) ./ sumwt
    psf   = real.(adjoint(p) * Vector{ComplexF64}(complex.(wt))) ./ sumwt
    (image=img, psf=psf, cell=Float64(cell), sumwt=sumwt)
end

function dirty_image_dft(uv::AbstractMatrix, vis::AbstractVector, wt::AbstractVector;
                         npix::Int=64, cell::Real=nyquist_cell(uv) / 3)
    img = zeros(npix, npix)
    psf = zeros(npix, npix)
    c0  = npix ÷ 2 + 1
    for il in 1:npix, im in 1:npix
        l = (il - c0) * cell
        m = (im - c0) * cell
        acc  = 0.0 + 0.0im
        pacc = 0.0 + 0.0im
        for j in eachindex(vis)
            ph = cispi(2 * (uv[1, j] * l + uv[2, j] * m))
            acc  += wt[j] * vis[j] * ph
            pacc += wt[j] * ph
        end
        img[il, im] = real(acc)
        psf[il, im] = real(pacc)
    end
    sumwt = sum(wt)
    (image=img ./ sumwt, psf=psf ./ sumwt, cell=Float64(cell), sumwt=sumwt)
end

function stokes_samples(v::VisibilityDataset; time_stride::Int=1, chan_stride::Int=1,
                        chanavg::Int=1)
    Data.n_pol(v) == 4 || throw(ArgumentError(
        "stokes_samples needs all four correlation products; this dataset has " *
        "$(Data.n_pol(v))"))
    M = count_samples(v, chanavg, time_stride, chan_stride, true)
    uvw = Matrix{Float64}(undef, 3, M)
    vis = Matrix{ComplexF64}(undef, 4, M)
    wt  = Vector{Float64}(undef, M)
    n = stokes_samples!(uvw, vis, wt, 0, v; time_stride, chan_stride, chanavg)
    view(uvw, :, 1:n), view(vis, :, 1:n), view(wt, 1:n)
end

function count_samples(v::VisibilityDataset, chanavg::Int, time_stride::Int,
                       chan_stride::Int, allpol::Bool)
    npol = Data.n_pol(v)
    nt, nbl, nspw, nchan = Data.n_time(v), Data.n_baseline(v),
                           Data.n_spw(v), Data.n_chan(v)
    groups = chan_groups(nchan, chanavg)
    ok = allpol ? (c, s, bl, t) -> !any(p -> v.flags[p, c, s, bl, t], 1:4) :
                  (c, s, bl, t) -> !(v.flags[1, c, s, bl, t] || v.flags[npol, c, s, bl, t])
    M = 0
    for t in 1:time_stride:nt, bl in 1:nbl, s in 1:nspw
        Float64(v.weights[s, bl, t]) > 0 || continue
        for g in groups
            any(c -> (c - 1) % chan_stride == 0 && ok(c, s, bl, t), g) && (M += 1)
        end
    end
    M
end

function stokes_samples!(uvw::AbstractMatrix, vis::AbstractMatrix, wt::AbstractVector,
                         offset::Int, v::VisibilityDataset;
                         time_stride::Int=1, chan_stride::Int=1, chanavg::Int=1)
    Data.n_pol(v) == 4 || throw(ArgumentError(
        "stokes_samples needs all four correlation products; this dataset has " *
        "$(Data.n_pol(v))"))
    linear = any(c -> c in (:XX, :XY, :YX, :YY), v.corr_type)
    nt, nbl, nspw, nchan = Data.n_time(v), Data.n_baseline(v),
                           Data.n_spw(v), Data.n_chan(v)
    groups = chan_groups(nchan, chanavg)
    good(c, s, bl, t) = !any(p -> v.flags[p, c, s, bl, t], 1:4)

    k = offset
    for t in 1:time_stride:nt, bl in 1:nbl, s in 1:nspw
        u_m, v_m, w_m = v.uvw[1, bl, t], v.uvw[2, bl, t], v.uvw[3, bl, t]
        w_s = Float64(v.weights[s, bl, t])
        w_s > 0 || continue
        for g in groups
            I = zero(ComplexF64); Q = zero(ComplexF64)
            U = zero(ComplexF64); V = zero(ComplexF64)
            νsum = 0.0; n = 0
            for c in g
                (c - 1) % chan_stride == 0 || continue
                good(c, s, bl, t) || continue
                pp = ComplexF64(v.vis[1, c, s, bl, t])   # RR, or XX
                pc = ComplexF64(v.vis[2, c, s, bl, t])   # RL, or XY
                cp = ComplexF64(v.vis[3, c, s, bl, t])   # LR, or YX
                cc = ComplexF64(v.vis[4, c, s, bl, t])   # LL, or YY
                all(isfinite, (real(pp), imag(pp), real(pc), imag(pc),
                               real(cp), imag(cp), real(cc), imag(cc))) || continue
                if linear
                    I += 0.5 * (pp + cc); Q += 0.5 * (pp - cc)
                    U += 0.5 * (pc + cp); V += 0.5 * (pc - cp) / im
                else
                    I += 0.5 * (pp + cc); V += 0.5 * (pp - cc)
                    Q += 0.5 * (pc + cp); U += 0.5 * (pc - cp) / im
                end
                νsum += v.freqs[c, s]; n += 1
            end
            n > 0 || continue
            k += 1
            scale = (νsum / n) / C_LIGHT
            uvw[1, k] = u_m * scale; uvw[2, k] = v_m * scale; uvw[3, k] = w_m * scale
            vis[1, k] = I / n; vis[2, k] = Q / n
            vis[3, k] = U / n; vis[4, k] = V / n
            wt[k] = 2 * w_s * n
        end
    end
    k - offset
end

function uvw_samples!(uvw::AbstractMatrix, vis::AbstractVector, wt::AbstractVector,
                      offset::Int, v::VisibilityDataset;
                      time_stride::Int=1, chan_stride::Int=1, chanavg::Int=1)
    npol = Data.n_pol(v)
    rr, ll = 1, npol
    nt, nbl, nspw, nchan = Data.n_time(v), Data.n_baseline(v),
                           Data.n_spw(v), Data.n_chan(v)
    groups = chan_groups(nchan, chanavg)
    ok(c, s, bl, t) = !(v.flags[rr, c, s, bl, t] || v.flags[ll, c, s, bl, t])

    k = offset
    for t in 1:time_stride:nt, bl in 1:nbl, s in 1:nspw
        u_m, v_m, w_m = v.uvw[1, bl, t], v.uvw[2, bl, t], v.uvw[3, bl, t]
        w_s = Float64(v.weights[s, bl, t])
        w_s > 0 || continue
        for g in groups
            z = zero(ComplexF64); νsum = 0.0; n = 0
            for c in g
                (c - 1) % chan_stride == 0 || continue
                ok(c, s, bl, t) || continue
                y = 0.5 * (ComplexF64(v.vis[rr, c, s, bl, t]) +
                           ComplexF64(v.vis[ll, c, s, bl, t]))
                isfinite(real(y)) && isfinite(imag(y)) || continue
                z += y; νsum += v.freqs[c, s]; n += 1
            end
            n > 0 || continue
            k += 1
            scale = (νsum / n) / C_LIGHT
            uvw[1, k] = u_m * scale; uvw[2, k] = v_m * scale; uvw[3, k] = w_m * scale
            vis[k] = z / n
            wt[k]  = 2 * w_s * n
        end
    end
    k - offset
end
