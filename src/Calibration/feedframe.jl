function parallactic_table(v::VisibilityDataset; basis::Symbol=feed_basis(v),
                           dut1::Real=0.0, eop=nothing)
    basis in (:circular, :linear) ||
        throw(ArgumentError("basis must be :circular or :linear, got :$basis"))
    χ = feed_angles(v; dut1, eop)
    nant, nt = size(χ)
    nspw = Data.n_spw(v)
    nrec = basis === :circular ? 2 : 4
    gains = Array{ComplexF64,5}(undef, nrec, 1, nspw, nant, nt)
    for t in 1:nt, a in 1:nant
        if basis === :circular
            p, q = cis(-χ[a, t]), cis(χ[a, t])
            for s in 1:nspw
                gains[1, 1, s, a, t] = p
                gains[2, 1, s, a, t] = q
            end
        else
            sn, cs = sincos(χ[a, t])
            for s in 1:nspw           
                gains[1, 1, s, a, t] = cs
                gains[2, 1, s, a, t] = -sn
                gains[3, 1, s, a, t] = sn
                gains[4, 1, s, a, t] = cs
            end
        end
    end
    GainTable(:P, copy(v.antenna_ids), copy(v.spw_index), copy(v.time_ns),
              gains, trues(nrec, 1, nspw, nant, nt))
end

feed_basis(v::VisibilityDataset) =
    any(c -> c in (:XX, :XY, :YX, :YY), v.corr_type) ? :linear : :circular
