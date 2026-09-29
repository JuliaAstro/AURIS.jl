reference_frequency(scn::Scenario) = mean(centre_frequency(s) for s in scn.spws)

function imaging_cell(sim::SimulationResult, field::Integer; cellfrac=nothing)
    scn = sim.scenario
    scn.grid.cell > 0 && return scn.grid.cell
    cf = cellfrac === nothing ? scn.grid.cellfrac : Float64(cellfrac)

    νmax = maximum(maximum(frequencies(s)) for s in scn.spws)
    maxuv = 0.0
    for (i, sc) in enumerate(scn.scans)
        sc.field == field || continue
        U = scan_uvw(scn, i)
        for t in axes(U, 3), bl in axes(U, 2), ax in 1:2
            maxuv = max(maxuv, abs(U[ax, bl, t]) * νmax / C_LIGHT)
        end
    end
    maxuv > 0 || error("field $field has no scans, so no cell size can be derived")
    1 / (2 * maxuv) / cf
end

function render_sky(sky::SkyModel, ra0::Real, dec0::Real, npix::Integer, cell::Real,
                    ν::Real; beam::Union{Nothing,PrimaryBeamModel}=nothing,
                    stokes::Integer=1)
    1 <= stokes <= 4 || error("stokes must be 1 (I), 2 (Q), 3 (U) or 4 (V); got $stokes")
    img = zeros(Float64, npix, npix)
    c0 = npix ÷ 2 + 1
    for comp in sky.components
        l, m, _ = direction_cosines(comp, ra0, dec0)
        S = Simulation.stokes(comp, ν)[stokes]
        beam === nothing || (S *= beam_response(beam, l, m, ν))
        S == 0 && continue
        _deposit!(img, comp, l, m, S, c0, cell, npix)
    end
    img
end

function render_stokes_cube(sky::SkyModel, ra0::Real, dec0::Real, npix::Integer,
                            cell::Real, ν::Real;
                            beam::Union{Nothing,PrimaryBeamModel}=nothing)
    cube = Array{Float64,3}(undef, npix, npix, 4)
    for s in 1:4
        cube[:, :, s] = render_sky(sky, ra0, dec0, npix, cell, ν; beam, stokes=s)
    end
    cube
end

polarised_intensity(cube::AbstractArray{<:Real,3}) =
    hypot.(@view(cube[:, :, 2]), @view(cube[:, :, 3]))

function fractional_polarisation(cube::AbstractArray{<:Real,3};
                                 threshold::Real=1e-6 * maximum(abs, @view cube[:, :, 1]))
    I = @view cube[:, :, 1]
    p = polarised_intensity(cube)
    map((i, q) -> abs(i) < threshold ? NaN : q / i, I, p)
end

function polarisation_angle(cube::AbstractArray{<:Real,3};
                            threshold::Real=1e-6 * maximum(abs, @view cube[:, :, 1]))
    I, Q, U = eachslice(cube; dims=3)
    map((i, q, u) -> abs(i) < threshold ? NaN : 0.5 * atan(u, q), I, Q, U)
end

function _deposit_point!(img, l, m, S, c0, cell, npix)
    x = l / cell + c0
    y = m / cell + c0
    i0, j0 = floor(Int, x), floor(Int, y)
    fx, fy = x - i0, y - j0
    for (di, wx) in ((0, 1 - fx), (1, fx)), (dj, wy) in ((0, 1 - fy), (1, fy))
        i, j = i0 + di, j0 + dj
        (1 <= i <= npix && 1 <= j <= npix) || continue
        img[i, j] += S * wx * wy
    end
    img
end

_deposit!(img, ::PointSource, l, m, S, c0, cell, npix) =
    _deposit_point!(img, l, m, S, c0, cell, npix)

function _deposit!(img, g::GaussianSource, l, m, S, c0, cell, npix)
    g.minor < cell && return _deposit_point!(img, l, m, S, c0, cell, npix)

    σmaj = g.major / (2 * sqrt(2 * log(2)))
    σmin = g.minor / (2 * sqrt(2 * log(2)))
    sφ, cφ = sincos(g.pa)
    reach = ceil(Int, 4 * σmaj / cell)
    ic = l / cell + c0
    jc = m / cell + c0
    i1, i2 = max(1, floor(Int, ic) - reach), min(npix, ceil(Int, ic) + reach)
    j1, j2 = max(1, floor(Int, jc) - reach), min(npix, ceil(Int, jc) + reach)
    (i1 > i2 || j1 > j2) && return img

    acc = 0.0
    patch = zeros(Float64, i2 - i1 + 1, j2 - j1 + 1)
    for j in j1:j2, i in i1:i2
        dl = (i - c0) * cell - l
        dm = (j - c0) * cell - m
        p = dl * sφ + dm * cφ
        q = dl * cφ - dm * sφ
        w = exp(-0.5 * ((p / σmaj)^2 + (q / σmin)^2))
        patch[i - i1 + 1, j - j1 + 1] = w
        acc += w
    end
    acc > 0 || return _deposit_point!(img, l, m, S, c0, cell, npix)
    @views img[i1:i2, j1:j2] .+= (S / acc) .* patch
    img
end

convolve_beam(cube::AbstractArray{<:Real,3}, cell::Real, beam::NTuple{3,<:Real}) =
    cat((convolve_beam(view(cube, :, :, s), cell, beam) for s in axes(cube, 3))...;
        dims=3)

function convolve_beam(img::AbstractMatrix{<:Real}, cell::Real,
                       beam::NTuple{3,<:Real})
    bmaj, bmin, bpa = beam
    npix = size(img, 1)
    σmaj = bmaj / (2 * sqrt(2 * log(2))) / cell
    σmin = bmin / (2 * sqrt(2 * log(2))) / cell
    reach = ceil(Int, 4 * max(σmaj, σmin))
    sφ, cφ = sincos(bpa)

    k = zeros(Float64, 2reach + 1, 2reach + 1)
    for j in -reach:reach, i in -reach:reach
        p = i * sφ + j * cφ
        q = i * cφ - j * sφ
        k[i + reach + 1, j + reach + 1] = exp(-0.5 * ((p / σmaj)^2 + (q / σmin)^2))
    end
    out = zeros(Float64, size(img))
    for j in axes(img, 2), i in axes(img, 1)
        v = img[i, j]
        v == 0 && continue
        for dj in -reach:reach, di in -reach:reach
            ii, jj = i + di, j + dj
            (1 <= ii <= npix && 1 <= jj <= size(img, 2)) || continue
            out[ii, jj] += v * k[di + reach + 1, dj + reach + 1]
        end
    end
    out
end

write_sky_fits(path::AbstractString, image::AbstractMatrix{<:Real}; kwargs...) =
    write_sky_fits(path, reshape(image, size(image, 1), size(image, 2), 1); kwargs...)

function write_sky_fits(path::AbstractString, cube::AbstractArray{<:Real,3};
                        ra::Real, dec::Real, cell::Real, freq::Real,
                        bandwidth::Real=0.0, beam=nothing,
                        bunit::AbstractString="JY/PIXEL",
                        object::AbstractString="",
                        telescope::AbstractString="EVLA",
                        date_obs::AbstractString="",
                        origin::AbstractString="AURIS.Simulation",
                        comment::AbstractString="")
    nx, ny, ns = size(cube)
    celldeg = cell * 180 / π
    scard(key, value) = Card(key, value; slash = 72)
    fcard(key, value, c = "") = Card(key, round(Float64(value); sigdigits = 12), c)
    data = Array{Float32,4}(undef, nx, ny, 1, ns)
    for s in 1:ns
        data[:, :, 1, s] .= Float32.(reverse(view(cube, :, :, s); dims=1))
    end

    cards = [Card("SIMPLE", true, "conforms to FITS standard"),
             Card("BITPIX", -32, "IEEE 32-bit float"),
             Card("NAXIS", 4),
             Card("NAXIS1", nx), Card("NAXIS2", ny),
             Card("NAXIS3", 1), Card("NAXIS4", ns),
             scard("BUNIT", bunit),
             scard("BTYPE", "Intensity"),
             scard("OBJECT", object),
             scard("TELESCOP", telescope),
             scard("ORIGIN", origin),
             Card("EQUINOX", 2000.0),
             scard("RADESYS", "FK5"),
             scard("SPECSYS", "TOPOCENT"),
             scard("CTYPE1", "RA---SIN"),
             fcard("CRVAL1", mod(ra * 180 / π, 360.0), "deg"),
             fcard("CDELT1", -celldeg, "deg"),
             fcard("CRPIX1", nx - nx ÷ 2),
             scard("CUNIT1", "deg"),
             scard("CTYPE2", "DEC--SIN"),
             fcard("CRVAL2", dec * 180 / π, "deg"),
             fcard("CDELT2", celldeg, "deg"),
             fcard("CRPIX2", ny ÷ 2 + 1),
             scard("CUNIT2", "deg"),
             scard("CTYPE3", "FREQ"),
             fcard("CRVAL3", freq, "Hz"),
             fcard("CDELT3", bandwidth > 0 ? bandwidth : 1.0, "Hz"),
             fcard("CRPIX3", 1.0),
             scard("CUNIT3", "Hz"),
             scard("CTYPE4", "STOKES"),
             fcard("CRVAL4", 1.0, ns == 1 ? "Stokes I" : "1,2,3,4 = I,Q,U,V"),
             fcard("CDELT4", 1.0),
             fcard("CRPIX4", 1.0)]
    isempty(date_obs) || push!(cards, scard("DATE-OBS", date_obs))
    if beam !== nothing
        push!(cards, fcard("BMAJ", beam[1] * 180 / π, "deg, restoring beam"))
        push!(cards, fcard("BMIN", beam[2] * 180 / π, "deg"))
        push!(cards, fcard("BPA", beam[3] * 180 / π, "deg"))
    end
    isempty(comment) || push!(cards, scard("HISTORY1", comment))

    write(path, HDU[HDU{FITSFiles.Primary}(cards, data)])
    path
end
