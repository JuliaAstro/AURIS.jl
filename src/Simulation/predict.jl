function scan_uvw(scn::Scenario, iscan::Integer; dut1::Real=0.0, eop=nothing)
    sc = scn.scans[iscan]
    fld = scn.fields[sc.field]
    B = baseline_vectors(scn.array)
    times = integration_times(scn, sc)
    uvw = Array{Float64,3}(undef, 3, size(B, 2), length(times))
    for (t, tns) in enumerate(times)
        uvw!(view(uvw, :, :, t), B, tai_ns_to_jd_utc(tns), fld.ra, fld.dec; dut1, eop)
    end
    uvw
end

function corr_from_stokes(ct::AbstractString, I::Complex, Q::Complex,
                          U::Complex, V::Complex)
    ct == "RR" ? I + V :
    ct == "LL" ? I - V :
    ct == "RL" ? Q + im * U :
    ct == "LR" ? Q - im * U :
    ct == "XX" ? I + Q :
    ct == "YY" ? I - Q :
    ct == "XY" ? U + im * V :
    ct == "YX" ? U - im * V :
    error("unsupported correlation product \"$ct\"")
end

function predict_scan!(vis::AbstractArray{Complex{T},5}, scn::Scenario, sky::SkyModel,
                       iscan::Integer; uvw::Union{Nothing,Array{Float64,3}}=nothing,
                       compfac::Union{Nothing,Array{Float64,3}}=nothing) where {T}
    sc = scn.scans[iscan]
    fld = scn.fields[sc.field]
    U = uvw === nothing ? scan_uvw(scn, iscan) : uvw

    npol, nchan, nspw, nbl, ntime = size(vis)
    npol == n_pol(scn) || throw(DimensionMismatch("vis has $npol pol, scenario has $(n_pol(scn))"))
    nbl == size(U, 2) || throw(DimensionMismatch("vis has $nbl baselines, uvw has $(size(U,2))"))
    ntime == size(U, 3) || throw(DimensionMismatch("vis has $ntime times, uvw has $(size(U,3))"))

    ncomp = length(sky)
    ncomp == 0 && (fill!(vis, zero(Complex{T})); return vis)

    lmn = [direction_cosines(c, fld.ra, fld.dec) for c in sky.components]
    freqs = [frequencies(s) for s in scn.spws]

    SI = Array{Float64,3}(undef, ncomp, nchan, nspw)
    SQ, SU, SV = similar(SI), similar(SI), similar(SI)
    for s in 1:nspw, c in 1:nchan, k in 1:ncomp
        i, q, u, v = stokes(sky.components[k], freqs[s][c])
        SI[k, c, s] = i; SQ[k, c, s] = q; SU[k, c, s] = u; SV[k, c, s] = v
    end

    ct = scn.corrtypes
    Threads.@threads for bl in 1:nbl
        @inbounds for t in 1:ntime
            um, vm, wm = U[1, bl, t], U[2, bl, t], U[3, bl, t]
            for s in 1:nspw
                fs = freqs[s]
                for c in 1:nchan
                    invλ = fs[c] / C_LIGHT
                    u = um * invλ; v = vm * invλ; w = wm * invλ
                    aI = zero(ComplexF64); aQ = zero(ComplexF64)
                    aU = zero(ComplexF64); aV = zero(ComplexF64)
                    for k in 1:ncomp
                        l, m, n = lmn[k]
                        dd = compfac === nothing ? 1.0 : compfac[k, bl, t]
                        dd == 0 && continue
                        g = dd * visibility_shape(sky.components[k], u, v) *
                            cis(-2π * (u * l + v * m + w * (n - 1)))
                        aI += SI[k, c, s] * g
                        aQ += SQ[k, c, s] * g
                        aU += SU[k, c, s] * g
                        aV += SV[k, c, s] * g
                    end
                    for p in 1:npol
                        vis[p, c, s, bl, t] =
                            Complex{T}(corr_from_stokes(ct[p], aI, aQ, aU, aV))
                    end
                end
            end
        end
    end
    vis
end

function predict_scan(scn::Scenario, sky::SkyModel, iscan::Integer;
                      T::Type{<:Complex}=ComplexF32,
                      uvw::Union{Nothing,Array{Float64,3}}=nothing,
                      compfac::Union{Nothing,Array{Float64,3}}=nothing)
    sc = scn.scans[iscan]
    vis = Array{T,5}(undef, n_pol(scn), n_chan(scn), n_spw(scn),
                     n_baseline(scn), n_integration(scn, sc))
    predict_scan!(vis, scn, sky, iscan; uvw, compfac)
end

scan_bytes(scn::Scenario, iscan::Integer) =
    n_pol(scn) * n_chan(scn) * n_spw(scn) * n_baseline(scn) *
    n_integration(scn, iscan) * 8

dataset_bytes(scn::Scenario) = sum(i -> scan_bytes(scn, i), eachindex(scn.scans); init=0)