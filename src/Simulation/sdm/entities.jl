const SDM_SCHEMA_VERSION = "3"
const SDM_DOC_VERSION = "1"

struct UIDMinter
    stamp::String
end

UIDMinter(scn::Scenario) = UIDMinter(string(observation_span(scn)[1]))

asdm_uid(u::UIDMinter) = "uid:///evla/sdm/$(u.stamp)"
table_uid(u::UIDMinter, name::AbstractString) = "uid:///evla/sdm/$(u.stamp)/$name"
execblock_uid(u::UIDMinter) = "uid:///evla/execblock/$(u.stamp)"
sbsummary_uid(u::UIDMinter) = "uid:///evla/sbsummary/$(u.stamp)"
obsunit_uid(u::UIDMinter) = "uid:///evla/obsunitset/$(u.stamp)"
project_uid(u::UIDMinter, project::AbstractString) = "uid:///evla/project/$project"

bdf_uid(u::UIDMinter, iscan::Integer) = "uid:///evla/bdf/$(u.stamp)/$iscan"

asdm_entity(u::UIDMinter) =
    Entity(asdm_uid(u), "", "ASDM", SDM_SCHEMA_VERSION, SDM_DOC_VERSION)

table_entity(u::UIDMinter, name::AbstractString) =
    Entity(table_uid(u, name), "", "$(name)Table", SDM_SCHEMA_VERSION, SDM_DOC_VERSION)

entity_ref(id::AbstractString, type::AbstractString; part::AbstractString="X00000000") =
    EntityRef(id, part, type, SDM_DOC_VERSION)

make_table(u::UIDMinter, name::AbstractString, rows::Vector{T}) where {T} =
    Table{T}(name, table_entity(u, name), asdm_entity(u), rows)
