function auto_products(crosspol::AbstractVector{<:AbstractString})
    length(crosspol) == 4 || error(
        "the SDM writer emits full-polarisation BDFs only (got $(length(crosspol)) " *
        "products: $(join(crosspol, ' '))). The autocorrelation block size only " *
        "agrees with the physical layout when numCorr == 4; see auto_products.")
    par = [p for p in crosspol if p[1] == p[2]]
    cross = [p for p in crosspol if p[1] != p[2]]
    vcat(par, [first(cross)])
end

function cross_float_count(scn::Scenario)
    nbl = n_baseline(scn)
    per = sum(s.nchan * length(scn.corrtypes) * 2 for s in scn.spws)
    per * nbl
end

function auto_float_count(scn::Scenario)
    ap = auto_products(scn.corrtypes)
    perchan = sum(p[1] == p[2] ? 1 : 2 for p in ap)
    per = sum(s.nchan * perchan for s in scn.spws)
    per * n_antenna(scn)
end

cross_byte_count(scn::Scenario) = cross_float_count(scn) * 4
auto_byte_count(scn::Scenario) = auto_float_count(scn) * 4

byte_order_name() = Base.ENDIAN_BOM == 0x04030201 ? "Little_Endian" : "Big_Endian"

const BDF_NS = "http://Alma/XASDM/sdmbin"
const XLINK_NS = "http://www.w3.org/1999/xlink"

subset_path(iscan::Integer, k::Integer) = "1/$iscan/$k"

function bdf_header_xml(scn::Scenario, u::UIDMinter, iscan::Integer, ntime::Integer)
    io = IOBuffer()
    ap = join(auto_products(scn.corrtypes), " ")
    xp = join(scn.corrtypes, " ")
    t0 = utc_to_tai_ns(scn.scans[iscan].start)

    print(io, "<?xml version=\"1.0\" encoding=\"UTF-8\"?>")
    print(io, "<sdmDataHeader xmlns=\"", BDF_NS, "\" xmlns:xl=\"", XLINK_NS, "\"")
    print(io, " byteOrder=\"", byte_order_name(), "\" projectPath=\"1/", iscan, "/\">")
    print(io, "<startTime>", t0, "</startTime>")
    print(io, "<dataOID xl:href=\"", bdf_uid(u, iscan),
          "\" xl:title=\"science data\"/>")
    print(io, "<dimensionality axes=\"TIM\">1</dimensionality>")
    print(io, "<execBlock xl:href=\"", execblock_uid(u), "\" xl:title=\"ExecBlock\"/>")
    print(io, "<numAntenna>", n_antenna(scn), "</numAntenna>")
    print(io, "<correlationMode>CROSS_AND_AUTO</correlationMode>")
    print(io, "<spectralResolution>FULL_RESOLUTION</spectralResolution>")
    print(io, "<processorType>CORRELATOR</processorType>")
    print(io, "<dataStruct apc=\"AP_UNCORRECTED\">")

    for bb in unique(s.baseband for s in scn.spws)
        print(io, "<baseband name=\"", bb, "\">")
        for (i, s) in enumerate(scn.spws)
            s.baseband == bb || continue
            print(io, "<spectralWindow sw=\"", i, "\"",
                  " crossPolProducts=\"", xp, "\"",
                  " sdPolProducts=\"", ap, "\"",
                  " scaleFactor=\"1.000000\"",
                  " numSpectralPoint=\"", s.nchan, "\"",
                  " numBin=\"1\" sideband=\"NOSB\"/>")
        end
        print(io, "</baseband>")
    end
    print(io, "<crossData size=\"", cross_float_count(scn), "\"/>")
    print(io, "<autoData size=\"", auto_float_count(scn), "\" normalized=\"false\"/>")
    print(io, "</dataStruct></sdmDataHeader>")
    String(take!(io))
end

function bdf_subset_xml(iscan::Integer, k::Integer, time_ns::Integer,
                        interval_ns::Integer)
    path = subset_path(iscan, k)
    io = IOBuffer()
    print(io, "<?xml version=\"1.0\" encoding=\"UTF-8\"?>")
    print(io, "<sdmDataSubsetHeader xmlns=\"", BDF_NS, "\" xmlns:xl=\"", XLINK_NS,
          "\" projectPath=\"", path, "/\">")
    print(io, "<schedulePeriodTime><time>", time_ns, "</time>",
          "<interval>", interval_ns, "</interval></schedulePeriodTime>")
    print(io, "<dataStruct xl:href=\"", path, "\"/>")
    print(io, "<crossData xl:href=\"", path, "/crossData.bin\" type=\"FLOAT32_TYPE\"/>")
    print(io, "<autoData xl:href=\"", path, "/autoData.bin\"/>")
    print(io, "</sdmDataSubsetHeader>")
    String(take!(io))
end
