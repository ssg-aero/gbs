#pragma once

/**
 * @file model.h
 * @brief Native BREP core, stage 1: data model.
 *
 * Design: docs/sources/design/brep_core.md, sections 2 to 4.
 *
 * The topology is stored in an arena, `gbs::brep::Model<T>`: one contiguous
 * table per entity type, entities designated by typed ids (`VertexId`,
 * `EdgeId`, ...). Relations between entities are ids, never pointers.
 * Geometry (curves, surfaces) stays outside the arena as `std::shared_ptr`,
 * shared with the rest of gbs.
 *
 * Orientation is carried by usage: a `CoEdge` is an edge seen from a wire
 * (edge + sense + pcurve), a `FaceUse` is a face seen from a shell.
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <expected>
#include <functional>
#include <limits>
#include <memory>
#include <unordered_map>
#include <optional>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <variant>
#include <vector>

#include <gbs/gbslib.h>
#include <gbs/gbsconstants.h>
#include <gbs/exceptions.h>
#include <gbs/bscurve.h>
#include <gbs/bssurf.h>
#include <gbs-brep/placement.h>

namespace gbs::brep
{
    // =========================================================================
    // Typed identifiers
    // =========================================================================

    /// Sentinel index of an invalid id.
    inline constexpr std::uint32_t npos = std::numeric_limits<std::uint32_t>::max();

    /// Entity kinds, in descending order of the topological hierarchy.
    enum class ShapeType : std::uint8_t
    {
        Vertex,
        Edge,
        Wire,
        Face,
        Shell,
        Solid,
        Compound
    };

    /**
     * @brief Typed identifier of an entity of a `Model`: an index into the
     * table of entities of kind `K`. Cheap to copy, compare and hash. Unlike
     * an OpenCascade `Handle(...)`, it owns nothing and counts no reference:
     * it is valid as long as the model that issued it has not erased the
     * entity nor been compacted.
     */
    template <ShapeType K>
    struct Id
    {
        static constexpr ShapeType type = K;
        std::uint32_t index{npos};

        [[nodiscard]] constexpr bool valid() const noexcept { return index != npos; }
        friend constexpr auto operator<=>(const Id &, const Id &) = default;
    };

    using VertexId   = Id<ShapeType::Vertex>;
    using EdgeId     = Id<ShapeType::Edge>;
    using WireId     = Id<ShapeType::Wire>;
    using FaceId     = Id<ShapeType::Face>;
    using ShellId    = Id<ShapeType::Shell>;
    using SolidId    = Id<ShapeType::Solid>;
    using CompoundId = Id<ShapeType::Compound>;

    /// Id of any kind: what a `Compound` holds and what explorers accept.
    using ShapeId = std::variant<VertexId, EdgeId, WireId, FaceId, ShellId, SolidId, CompoundId>;

    [[nodiscard]] inline constexpr ShapeType shape_type(const ShapeId &id) noexcept
    {
        return std::visit([](auto h) { return decltype(h)::type; }, id);
    }

    [[nodiscard]] inline constexpr std::uint32_t shape_index(const ShapeId &id) noexcept
    {
        return std::visit([](auto h) { return h.index; }, id);
    }

    [[nodiscard]] inline constexpr bool valid(const ShapeId &id) noexcept
    {
        return shape_index(id) != npos;
    }

    // =========================================================================
    // Orientation
    // =========================================================================

    /// Sense of a usage (co-edge in a wire, face in a shell).
    enum class Orientation : std::uint8_t
    {
        Forward,
        Reversed
    };

    [[nodiscard]] inline constexpr Orientation reverse(Orientation o) noexcept
    {
        return o == Orientation::Forward ? Orientation::Reversed : Orientation::Forward;
    }

    /// Composition of two senses: Reversed ∘ Reversed == Forward.
    [[nodiscard]] inline constexpr Orientation compose(Orientation a, Orientation b) noexcept
    {
        return a == b ? Orientation::Forward : Orientation::Reversed;
    }

    // =========================================================================
    // Entities (plain data; behaviour lives in free functions)
    // =========================================================================

    template <std::floating_point T>
    struct Vertex
    {
        point<T, 3> pnt{};
        T tol{brep_default_tolerance<T>}; ///< radius of the confusion ball, > 0
    };

    template <std::floating_point T>
    struct Edge
    {
        std::shared_ptr<Curve<T, 3>> curve; ///< nullptr iff degenerate
        T u1{}, u2{};                       ///< bounds on curve, u1 < u2; the edge runs from v1 to v2 as u grows
        VertexId v1, v2;                    ///< v1 == v2 allowed (closed or degenerate edge)
        T tol{brep_default_tolerance<T>};   ///< radius of the tube around curve
        bool degenerate{false};             ///< edge reduced to a point (pole, apex)
        bool same_parameter{true};          ///< pcurves are parametrized like curve, up to tol
    };

    template <std::floating_point T>
    struct CoEdge
    {
        EdgeId edge;
        Orientation orient{Orientation::Forward}; ///< Forward: traversed from v1 to v2
        std::shared_ptr<Curve<T, 2>> pcurve;      ///< in the (u,v) space of the owning face; nullptr for a free wire
    };

    template <std::floating_point T>
    struct Wire
    {
        std::vector<CoEdge<T>> coedges; ///< ordered, chained end to end (according to each orientation)
        bool closed{false};
    };

    template <std::floating_point T>
    struct Face
    {
        std::shared_ptr<Surface<T, 3>> surface;
        std::vector<WireId> wires;        ///< wires[0] = outer boundary, then holes; all closed
        T tol{brep_default_tolerance<T>};
        bool natural_bounds{false};       ///< wires[0] is the parametric rectangle of surface
    };

    struct FaceUse
    {
        FaceId face;
        Orientation orient{Orientation::Forward}; ///< Forward: the surface normal points outside the shell
    };

    struct Shell
    {
        std::vector<FaceUse> faces;
        bool closed{false}; ///< every edge used exactly twice, in opposite senses
    };

    struct Solid
    {
        ShellId outer;
        std::vector<ShellId> voids; ///< cavities (STEP brep_with_voids); stored only at stage 1
    };

    struct Compound
    {
        std::vector<ShapeId> shapes;
    };

    // =========================================================================
    // Id remapping (result of compact() and append())
    // =========================================================================

    /**
     * @brief Old index -> new index for each entity table. An entry equal to
     * `npos` means the entity was dead (compact) or not copied (append).
     */
    struct IdRemap
    {
        /// One table per ShapeType, indexed by static_cast<std::size_t>(type).
        std::array<std::vector<std::uint32_t>, 7> tables;

        [[nodiscard]] auto table(ShapeType t) -> std::vector<std::uint32_t> & { return tables[static_cast<std::size_t>(t)]; }
        [[nodiscard]] auto table(ShapeType t) const -> const std::vector<std::uint32_t> & { return tables[static_cast<std::size_t>(t)]; }

        template <ShapeType K>
        [[nodiscard]] Id<K> map(Id<K> old) const
        {
            const auto &tbl = table(K);
            if (!old.valid() || old.index >= tbl.size())
                return Id<K>{};
            return Id<K>{tbl[old.index]};
        }

        [[nodiscard]] ShapeId map(const ShapeId &old) const
        {
            return std::visit([this](auto h) -> ShapeId { return map(h); }, old);
        }
    };

    // =========================================================================
    // Model
    // =========================================================================

    /**
     * @brief Arena owning every topological entity of a BREP model.
     *
     * Entities are addressed by typed ids. `erase()` only marks an entity
     * dead (tombstone) and never invalidates other ids; `compact()`
     * removes the dead entries, renumbers and returns the `IdRemap` to apply
     * to ids held outside the model. `erase()` does not cascade: the
     * caller is responsible for the consistency of the entities that still
     * reference the erased one (builders do it).
     */
    /**
     * @brief Provenance of a shape that is an instance of a part (an occurrence of an assembly):
     * every instance of the same part has the same key, and its placement maps the part's own
     * coordinates to the model's. The geometry stays duplicated per instance; the provenance
     * lets an exporter write the part once with the placements of its instances.
     */
    template <std::floating_point T>
    struct InstanceOf
    {
        std::uint64_t part{};  ///< key given by Model::newPart(), shared by the instances of a part
        Placement<T> place{};  ///< part coordinates -> model coordinates
    };

    // =========================================================================
    // Errors: result of the builders, exception carrying its reason
    // =========================================================================

    /// Reason of a builder failure.
    enum class BuildErrc : std::uint8_t
    {
        InvalidId,            ///< dead or invalid identifier in the input
        InvalidTolerance,     ///< tolerance not finite or not > 0
        InvalidPoint,         ///< point with a non finite coordinate
        NullCurve,            ///< no curve given
        UnboundedCurve,       ///< infinite parameter range (e.g. a Line) without explicit bounds
        InvalidBounds,        ///< u1 >= u2, or bounds outside the curve's range
        DegenerateEdge,       ///< the edge would be shorter than the tolerance
        VertexOffCurve,       ///< a given vertex is farther from the curve end than allowed
        EmptyInput,           ///< no edge given
        DuplicateEdge,        ///< the same edge given twice
        DegenerateEdgeInWire, ///< degenerate edges belong to face wires, built by face builders
        Branching,            ///< more than two edges meet at a vertex
        Disconnected,         ///< the edges do not form a single chain
        NullSurface,          ///< no surface given
        UnboundedSurface,     ///< infinite or empty parametric rectangle
        DegenerateSurface,    ///< the whole surface collapses (all four sides degenerate)
        WireNotClosed,        ///< a face boundary must be a closed wire
        WireInUse,            ///< the wire already bounds a face (or is given twice)
        EdgeOffSurface,       ///< an edge is farther than pcurve_tol from the surface
        CrossesSeam,          ///< an edge or a wire goes across the seam of a closed surface
        PCurveApproximation,  ///< the pcurve could not reach pcurve_tol
        DegenerateWire,       ///< a boundary encloses no area in the parametric space
        HoleOutsideOuter,     ///< a hole is not inside the outer boundary
        ShellNotClosed,       ///< a solid needs closed shells
        ShellNotOrientable,   ///< a solid needs consistently oriented shells
        ZeroVolume,           ///< the shell encloses no volume
        InvalidFile,          ///< a file that cannot be read or parsed, or contains no shape
        UnsupportedEntity,    ///< an entity of the file that the reader does not support (strict reading)
        NonGeneric,           ///< a configuration the operation does not handle (tangent or coincident faces, singular intersection)
        MissingPCurve,        ///< a co-edge of a face has no pcurve
        NotSameParameter,     ///< an edge is not parametrized like its pcurves
        InvalidOptions,       ///< an option out of its range (a degree, a number of samples, an angle of a mesh)
        UnsupportedVersion,   ///< a file written in a newer version of its format than the reader knows
        Cancelled,            ///< the caller asked the operation to stop (`StopRequested`): the model is left as it was (`StopRequested`: its live entities, not `brep::equal`)
    };

    [[nodiscard]] inline constexpr const char *to_string(BuildErrc c) noexcept
    {
        switch (c)
        {
        case BuildErrc::InvalidId: return "invalid id";
        case BuildErrc::InvalidTolerance: return "invalid tolerance";
        case BuildErrc::InvalidPoint: return "invalid point";
        case BuildErrc::NullCurve: return "null curve";
        case BuildErrc::UnboundedCurve: return "unbounded curve";
        case BuildErrc::InvalidBounds: return "invalid bounds";
        case BuildErrc::DegenerateEdge: return "degenerate edge";
        case BuildErrc::VertexOffCurve: return "vertex off curve";
        case BuildErrc::EmptyInput: return "empty input";
        case BuildErrc::DuplicateEdge: return "duplicate edge";
        case BuildErrc::DegenerateEdgeInWire: return "degenerate edge in wire";
        case BuildErrc::Branching: return "branching";
        case BuildErrc::Disconnected: return "disconnected";
        case BuildErrc::NullSurface: return "null surface";
        case BuildErrc::UnboundedSurface: return "unbounded surface";
        case BuildErrc::DegenerateSurface: return "degenerate surface";
        case BuildErrc::WireNotClosed: return "wire not closed";
        case BuildErrc::WireInUse: return "wire in use";
        case BuildErrc::EdgeOffSurface: return "edge off surface";
        case BuildErrc::CrossesSeam: return "crosses seam";
        case BuildErrc::PCurveApproximation: return "pcurve approximation";
        case BuildErrc::DegenerateWire: return "degenerate wire";
        case BuildErrc::HoleOutsideOuter: return "hole outside outer";
        case BuildErrc::ShellNotClosed: return "shell not closed";
        case BuildErrc::ShellNotOrientable: return "shell not orientable";
        case BuildErrc::ZeroVolume: return "zero volume";
        case BuildErrc::InvalidFile: return "invalid file";
        case BuildErrc::UnsupportedEntity: return "unsupported entity";
        case BuildErrc::NonGeneric: return "non-generic configuration";
        case BuildErrc::MissingPCurve: return "missing pcurve";
        case BuildErrc::NotSameParameter: return "not same parameter";
        case BuildErrc::InvalidOptions: return "invalid options";
        case BuildErrc::UnsupportedVersion: return "unsupported version";
        case BuildErrc::Cancelled: return "cancelled";
        }
        std::unreachable();
    }

    /**
     * @brief What a refusal of a blend (`fillet`, `chamfer` and the operations built on them) comes from,
     * beyond its code (`NonGeneric` mostly): what the user may change, for a message in the user's words.
     * `Unspecified` for the other failures. The English text of `BuildError::message` stays the detail.
     */
    enum class RefusalReason : std::uint8_t
    {
        Unspecified,    ///< not a refusal of a blend, or no reason given
        TooLarge,       ///< the radius or distance is too large for a face next to the edge (a contact runs off its face, a blend wider than a face, the contact of a chamfer folding past the centre of curvature of its edge: `BuildError::limit` then)
        Curvature,      ///< the radius exceeds a radius of curvature of a face on the side of the ball (`BuildError::limit`: the radius it must stay strictly below)
        TangentFaces,   ///< the faces of the edge are tangent along it, or nearly
        PartialChain,   ///< a chain of tangent edges blended in part (blend the whole chain)
        MixedConvexity, ///< an edge convex in places and concave in others, a mitre or a corner of convex and concave edges
        Overflow,       ///< the blend rolls over a sharp edge next to it, or cuts through a pocket it cannot fill
        Vertex,         ///< the blends at a vertex or at an end of their edges do not meet or end as handled
        Seam,           ///< a contact crossing a seam that cannot be crossed
        RadiusLaw,      ///< the radius law of a variable fillet (no envelope, a kink, not positive at an end)
        Approximation,  ///< a curve or a surface of the blend cannot be approximated within the tolerance
        FaceNotOfEdge,  ///< the face given for the first distance of a chamfer is not a face of the edge
        InvalidResult,  ///< the result is not a valid solid
        Unsupported,    ///< a combination of options not handled (a law of rho with a varying radius, a constant chord with a G2 section)
        Geometry,       ///< another failure of the geometry of the blend (a centre line, a section, an edge to split)
    };

    [[nodiscard]] inline constexpr const char *to_string(RefusalReason r) noexcept
    {
        switch (r)
        {
        case RefusalReason::Unspecified: return "unspecified";
        case RefusalReason::TooLarge: return "too large";
        case RefusalReason::Curvature: return "curvature";
        case RefusalReason::TangentFaces: return "tangent faces";
        case RefusalReason::PartialChain: return "partial chain";
        case RefusalReason::MixedConvexity: return "mixed convexity";
        case RefusalReason::Overflow: return "overflow";
        case RefusalReason::Vertex: return "vertex";
        case RefusalReason::Seam: return "seam";
        case RefusalReason::RadiusLaw: return "radius law";
        case RefusalReason::Approximation: return "approximation";
        case RefusalReason::FaceNotOfEdge: return "face not of edge";
        case RefusalReason::InvalidResult: return "invalid result";
        case RefusalReason::Unsupported: return "unsupported";
        case RefusalReason::Geometry: return "geometry";
        }
        std::unreachable();
    }

    /// Why a builder failed, with the entities involved when there are some.
    struct BuildError
    {
        BuildErrc code;
        std::string message;
        std::vector<ShapeId> shapes;
        RefusalReason reason{};                                     ///< what a refusal of a blend comes from (`Unspecified` otherwise)
        /// The limit of the size asked, when known; NaN otherwise. Exclusive: a size strictly below
        /// it may be built, the limit itself is refused (often for another reason: a fillet at the
        /// radius of curvature of a face, `TooLarge`). A bound, not a promise: exact on a primitive,
        /// read on the most curved point elsewhere; an application proposing the largest size takes
        /// a margin (0.999 of it). `Curvature`: the radius; `TooLarge` for a chamfer whose contact
        /// folds past the centre of curvature of its edge: the distance (the largest of a law, the
        /// first distance of a chamfer at an angle, the distance on the face named otherwise).
        double limit{std::numeric_limits<double>::quiet_NaN()};
    };

    template <typename V>
    using BuildResult = std::expected<V, BuildError>;

    /**
     * @brief The exception of a failure with its reason: thrown by `unwrap` and by the accessors of
     * `Model` (an invalid or dead id), so that an operation catching it keeps the reason and the
     * entities involved.
     */
    class BuildFailure : public BRepError
    {
        BuildError m_error;

    public:
        explicit BuildFailure(BuildError e) : BRepError{std::string(to_string(e.code)) + ": " + e.message}, m_error{std::move(e)} {}
        [[nodiscard]] auto error() const noexcept -> const BuildError & { return m_error; }
    };

    /**
     * @brief Cooperative stop of a long operation (a boolean, a mesh, the reading of a file, a
     * sweep, a blend), given in its options as `stop`: the operation calls it between two steps of
     * its work (two pairs of faces, two faces, two passes of the refinement of a face, two faces of
     * a file) and, when it returns true, stops there and fails with `BuildErrc::Cancelled`, the
     * model left as it was. Empty by default: nothing is called, the operation goes to its end.
     *
     * It is called from the thread that runs the operation, often (thousands of times a second at
     * most), so it must be cheap and safe to call while another thread asks for the stop: reading
     * an atomic flag, or `std::stop_token::stop_requested`
     * (`opts.stop = [t = source.get_token()] { return t.stop_requested(); }`). Once it has
     * returned true, it should keep doing so. It should not throw: an exception it throws counts as
     * a request to stop (the operation fails with `Cancelled`, the model as it was), and is lost.
     *
     * "The model as it was", after a stop as after any failure: the same live entities, equal to
     * those before the call; the tables keep the entries the operation added and erased (dead), so
     * `brep::equal` to a copy taken before the call is false until `Model::compact()` is called on
     * both (or the ids beyond the former sizes ignored).
     */
    using StopRequested = std::function<bool()>;

    namespace detail
    {
        /// Has the caller of an operation asked it to stop (`StopRequested`)? A callback that throws
        /// asks it, so that every operation leaves the model as it was.
        [[nodiscard]] inline bool stop_requested(const StopRequested &stop) noexcept
        {
            if (!stop)
                return false;
            try
            {
                return stop();
            }
            catch (...)
            {
                return true;
            }
        }

        /// The error of the operation `op` stopped on request.
        [[nodiscard]] inline auto cancelled(std::string_view op) -> BuildError
        {
            return BuildError{BuildErrc::Cancelled, std::string{op} + ": stopped on request", {}};
        }

        /**
         * A point where the operation `op` may stop: throws `BuildFailure` (`Cancelled`) when its
         * caller asked for it, for the operation to catch, roll the model back and return.
         */
        inline void stop_point(const StopRequested &stop, std::string_view op)
        {
            if (stop_requested(stop))
                throw BuildFailure(cancelled(op));
        }
    }

    template <std::floating_point T>
    class Model
    {
        template <typename E>
        struct Table
        {
            std::vector<E> items;
            std::vector<std::uint8_t> alive;
            std::size_t n_alive{0};

            auto add(E e) -> std::uint32_t
            {
#ifdef GBS_BREP_REALLOCATE_ON_ADD
                // (tests only: every addition moves the entities, so that a reference, a pointer or
                // a span kept on them across an addition reads freed memory under AddressSanitizer;
                // the small models of the tests rarely fill a table to its capacity. Never define it
                // outside a test executable, and then for the whole of it: defined in some of the
                // translation units of a program only, Model would have two definitions, a violation
                // of the one-definition rule)
                {
                    std::vector<E> moved;
                    moved.reserve(items.size() + 1);
                    for (auto &x : items)
                        moved.push_back(std::move(x));
                    items = std::move(moved);
                    std::vector<std::uint8_t> flags(alive.begin(), alive.end());
                    flags.reserve(alive.size() + 1);
                    alive = std::move(flags);
                }
#endif
                items.push_back(std::move(e));
                alive.push_back(1);
                ++n_alive;
                return static_cast<std::uint32_t>(items.size() - 1);
            }
            [[nodiscard]] bool is_alive(std::uint32_t i) const noexcept { return i < items.size() && alive[i]; }
            void erase(std::uint32_t i) noexcept
            {
                if (is_alive(i))
                {
                    alive[i] = 0;
                    --n_alive;
                }
            }
            /// new index for each old index (npos for dead), then drops dead items
            auto compact() -> std::vector<std::uint32_t>
            {
                std::vector<std::uint32_t> remap(items.size(), npos);
                std::vector<E> kept;
                kept.reserve(n_alive);
                for (std::size_t i{}; i < items.size(); ++i)
                {
                    if (alive[i])
                    {
                        remap[i] = static_cast<std::uint32_t>(kept.size());
                        kept.push_back(std::move(items[i]));
                    }
                }
                items = std::move(kept);
                alive.assign(items.size(), 1);
                return remap;
            }
        };

        Table<Vertex<T>> m_vertices;
        Table<Edge<T>> m_edges;
        Table<Wire<T>> m_wires;
        Table<Face<T>> m_faces;
        Table<Shell> m_shells;
        Table<Solid> m_solids;
        Table<Compound> m_compounds;

        // Optional attributes, sparse (empty for a native model): one table per ShapeType,
        // keyed by entity index. Kept in sync by erase / compact / append.
        std::array<std::unordered_map<std::uint32_t, std::string>, 7> m_names;
        std::array<std::unordered_map<std::uint32_t, std::int64_t>, 7> m_external_ids;
        std::array<std::unordered_map<std::uint32_t, InstanceOf<T>>, 7> m_instances;
        std::uint64_t m_next_part{1}; ///< next part key given by newPart()
        T m_unit_scale{1}; ///< length of one model unit in millimetres

        static std::size_t slot(ShapeType t) noexcept { return static_cast<std::size_t>(std::to_underlying(t)); }

        void check_alive(const ShapeId &s) const
        {
            if (!alive(s))
                throw BuildFailure({BuildErrc::InvalidId,
                                    std::string("invalid ") + type_name(shape_type(s)) + " id " + (valid(s) ? std::to_string(shape_index(s)) : std::string("npos")),
                                    {s}});
        }

        /// The table of kind K, const or not as the model (deducing this).
        template <ShapeType K>
        auto table(this auto &self) -> auto &
        {
            if constexpr (K == ShapeType::Vertex) return self.m_vertices;
            else if constexpr (K == ShapeType::Edge) return self.m_edges;
            else if constexpr (K == ShapeType::Wire) return self.m_wires;
            else if constexpr (K == ShapeType::Face) return self.m_faces;
            else if constexpr (K == ShapeType::Shell) return self.m_shells;
            else if constexpr (K == ShapeType::Solid) return self.m_solids;
            else return self.m_compounds;
        }

        /// The entity of an id, const or not as the model; throws BuildFailure (InvalidId) on an invalid or dead id.
        template <ShapeType K>
        auto entity(this auto &self, Id<K> h) -> auto &
        {
            self.check(h);
            return self.template table<K>().items[h.index];
        }

        static const char *type_name(ShapeType t) noexcept
        {
            switch (t)
            {
            case ShapeType::Vertex: return "vertex";
            case ShapeType::Edge: return "edge";
            case ShapeType::Wire: return "wire";
            case ShapeType::Face: return "face";
            case ShapeType::Shell: return "shell";
            case ShapeType::Solid: return "solid";
            default: return "compound";
            }
        }

        template <ShapeType K>
        void check(Id<K> h) const
        {
            if (!table<K>().is_alive(h.index))
            {
                throw BuildFailure({BuildErrc::InvalidId, std::string("invalid ") + type_name(K) + " id " + (h.valid() ? std::to_string(h.index) : std::string("npos")),
                                    {h}});
            }
        }

        // Rewrites every id stored in the entities through `remap`.
        void apply_remap(const IdRemap &remap)
        {
            for (auto &e : m_edges.items)
            {
                e.v1 = remap.map(e.v1);
                e.v2 = remap.map(e.v2);
            }
            for (auto &w : m_wires.items)
                for (auto &ce : w.coedges)
                    ce.edge = remap.map(ce.edge);
            for (auto &f : m_faces.items)
                for (auto &w : f.wires)
                    w = remap.map(w);
            for (auto &sh : m_shells.items)
                for (auto &fu : sh.faces)
                    fu.face = remap.map(fu.face);
            for (auto &so : m_solids.items)
            {
                so.outer = remap.map(so.outer);
                for (auto &v : so.voids)
                    v = remap.map(v);
            }
            for (auto &c : m_compounds.items)
                for (auto &s : c.shapes)
                    s = remap.map(s);
        }

    public:
        Model() = default;

        // ---- access (const or not as the model; throw BRepError on an invalid or dead id) ----

        [[nodiscard]] auto vertex(this auto &&self, VertexId h) -> auto & { return self.entity(h); }
        [[nodiscard]] auto edge(this auto &&self, EdgeId h) -> auto & { return self.entity(h); }
        [[nodiscard]] auto wire(this auto &&self, WireId h) -> auto & { return self.entity(h); }
        [[nodiscard]] auto face(this auto &&self, FaceId h) -> auto & { return self.entity(h); }
        [[nodiscard]] auto shell(this auto &&self, ShellId h) -> auto & { return self.entity(h); }
        [[nodiscard]] auto solid(this auto &&self, SolidId h) -> auto & { return self.entity(h); }
        [[nodiscard]] auto compound(this auto &&self, CompoundId h) -> auto & { return self.entity(h); }

        // ---- creation -------------------------------------------------------

        auto add(Vertex<T> v) -> VertexId { return VertexId{m_vertices.add(std::move(v))}; }
        auto add(Edge<T> e) -> EdgeId { return EdgeId{m_edges.add(std::move(e))}; }
        auto add(Wire<T> w) -> WireId { return WireId{m_wires.add(std::move(w))}; }
        auto add(Face<T> f) -> FaceId { return FaceId{m_faces.add(std::move(f))}; }
        auto add(Shell s) -> ShellId { return ShellId{m_shells.add(std::move(s))}; }
        auto add(Solid s) -> SolidId { return SolidId{m_solids.add(std::move(s))}; }
        auto add(Compound c) -> CompoundId { return CompoundId{m_compounds.add(std::move(c))}; }

        // ---- liveness, counts, iteration -----------------------------------

        template <ShapeType K>
        [[nodiscard]] bool alive(Id<K> h) const noexcept { return table<K>().is_alive(h.index); }

        [[nodiscard]] bool alive(const ShapeId &id) const noexcept
        {
            return std::visit([this](auto h) { return alive(h); }, id);
        }

        /// Number of live entities of kind K.
        template <ShapeType K>
        [[nodiscard]] std::size_t count() const noexcept { return table<K>().n_alive; }

        [[nodiscard]] std::size_t count(ShapeType t) const noexcept
        {
            switch (t)
            {
            case ShapeType::Vertex: return m_vertices.n_alive;
            case ShapeType::Edge: return m_edges.n_alive;
            case ShapeType::Wire: return m_wires.n_alive;
            case ShapeType::Face: return m_faces.n_alive;
            case ShapeType::Shell: return m_shells.n_alive;
            case ShapeType::Solid: return m_solids.n_alive;
            default: return m_compounds.n_alive;
            }
        }

        /// Size of the table of kind K, dead entries included (upper bound of a valid index).
        template <ShapeType K>
        [[nodiscard]] std::size_t capacity() const noexcept { return table<K>().items.size(); }

        /// Ids of the live entities of kind K, in increasing index order.
        template <typename Id>
        [[nodiscard]] auto ids() const -> std::vector<Id>
        {
            const auto &tbl = table<Id::type>();
            std::vector<Id> res;
            res.reserve(tbl.n_alive);
            for (std::uint32_t i{}; i < tbl.items.size(); ++i)
                if (tbl.alive[i])
                    res.push_back(Id{i});
            return res;
        }

        [[nodiscard]] bool empty() const noexcept
        {
            return m_vertices.n_alive + m_edges.n_alive + m_wires.n_alive + m_faces.n_alive +
                       m_shells.n_alive + m_solids.n_alive + m_compounds.n_alive == 0;
        }

        // ---- removal --------------------------------------------------------

        /// Marks the entity dead (nothing if it is already dead, or beyond the tables). Other ids
        /// stay valid; no cascade. Allocates nothing and does not throw.
        template <ShapeType K>
        void erase(Id<K> h) noexcept
        {
            table<K>().erase(h.index);
            m_names[slot(K)].erase(h.index);
            m_external_ids[slot(K)].erase(h.index);
            m_instances[slot(K)].erase(h.index);
        }

        void erase(const ShapeId &id)
        {
            std::visit([this](auto h) { erase(h); }, id);
        }

        /**
         * @brief Removes the dead entries and renumbers every table. Ids
         * stored inside the model are rewritten; ids held outside must be
         * translated with the returned `IdRemap` (dead ones map to invalid).
         */
        auto compact() -> IdRemap
        {
            IdRemap remap;
            remap.table(ShapeType::Vertex) = m_vertices.compact();
            remap.table(ShapeType::Edge) = m_edges.compact();
            remap.table(ShapeType::Wire) = m_wires.compact();
            remap.table(ShapeType::Face) = m_faces.compact();
            remap.table(ShapeType::Shell) = m_shells.compact();
            remap.table(ShapeType::Solid) = m_solids.compact();
            remap.table(ShapeType::Compound) = m_compounds.compact();
            apply_remap(remap);
            for (std::size_t t{}; t < 7; ++t)
            {
                const auto &r = remap.tables[t];
                auto rekey = [&r](auto &attrs) {
                    std::remove_cvref_t<decltype(attrs)> moved;
                    for (auto &[k, v] : attrs)
                        if (k < r.size() && r[k] != npos)
                            moved.emplace(r[k], std::move(v));
                    attrs = std::move(moved);
                };
                rekey(m_names[t]);
                rekey(m_external_ids[t]);
                rekey(m_instances[t]);
            }
            return remap;
        }

        /**
         * @brief Copies the live entities of `other` into this model. Geometry
         * is shared (same `shared_ptr`), not duplicated. Returns the map from
         * the ids of `other` to the ids in this model.
         */
        auto append(const Model &other) -> IdRemap
        {
            if (&other == this) // the copy loops would grow the tables they read
            {
                const Model copy = other;
                return append(copy);
            }
            if (other.m_unit_scale != m_unit_scale)
                throw BRepError("append: the models have different units (" + std::to_string(m_unit_scale) + " and " +
                                std::to_string(other.m_unit_scale) + " mm per unit)");
            IdRemap remap;
            auto copy_table = [](const auto &src, auto &dst) {
                std::vector<std::uint32_t> r(src.items.size(), npos);
                for (std::uint32_t i{}; i < src.items.size(); ++i)
                    if (src.alive[i])
                        r[i] = dst.add(src.items[i]);
                return r;
            };
            const auto first_edge = static_cast<std::uint32_t>(m_edges.items.size());
            const auto first_wire = static_cast<std::uint32_t>(m_wires.items.size());
            const auto first_face = static_cast<std::uint32_t>(m_faces.items.size());
            const auto first_shell = static_cast<std::uint32_t>(m_shells.items.size());
            const auto first_solid = static_cast<std::uint32_t>(m_solids.items.size());
            const auto first_compound = static_cast<std::uint32_t>(m_compounds.items.size());

            remap.table(ShapeType::Vertex) = copy_table(other.m_vertices, m_vertices);
            remap.table(ShapeType::Edge) = copy_table(other.m_edges, m_edges);
            remap.table(ShapeType::Wire) = copy_table(other.m_wires, m_wires);
            remap.table(ShapeType::Face) = copy_table(other.m_faces, m_faces);
            remap.table(ShapeType::Shell) = copy_table(other.m_shells, m_shells);
            remap.table(ShapeType::Solid) = copy_table(other.m_solids, m_solids);
            remap.table(ShapeType::Compound) = copy_table(other.m_compounds, m_compounds);

            // Rewrite the ids of the copied entities only.
            for (auto i = first_edge; i < m_edges.items.size(); ++i)
            {
                auto &e = m_edges.items[i];
                e.v1 = remap.map(e.v1);
                e.v2 = remap.map(e.v2);
            }
            for (auto i = first_wire; i < m_wires.items.size(); ++i)
                for (auto &ce : m_wires.items[i].coedges)
                    ce.edge = remap.map(ce.edge);
            for (auto i = first_face; i < m_faces.items.size(); ++i)
                for (auto &w : m_faces.items[i].wires)
                    w = remap.map(w);
            for (auto i = first_shell; i < m_shells.items.size(); ++i)
                for (auto &fu : m_shells.items[i].faces)
                    fu.face = remap.map(fu.face);
            for (auto i = first_solid; i < m_solids.items.size(); ++i)
            {
                auto &so = m_solids.items[i];
                so.outer = remap.map(so.outer);
                for (auto &v : so.voids)
                    v = remap.map(v);
            }
            for (auto i = first_compound; i < m_compounds.items.size(); ++i)
                for (auto &s : m_compounds.items[i].shapes)
                    s = remap.map(s);
            for (std::size_t t{}; t < 7; ++t)
            {
                const auto &r = remap.tables[t];
                for (const auto &[k, v] : other.m_names[t])
                    if (k < r.size() && r[k] != npos)
                        m_names[t].emplace(r[k], v);
                for (const auto &[k, v] : other.m_external_ids[t])
                    if (k < r.size() && r[k] != npos)
                        m_external_ids[t].emplace(r[k], v);
                // part keys of the other model are shifted after ours: two reads never mix their parts
                for (const auto &[k, v] : other.m_instances[t])
                    if (k < r.size() && r[k] != npos)
                        m_instances[t].emplace(r[k], InstanceOf<T>{v.part + m_next_part - 1, v.place});
            }
            m_next_part += other.m_next_part - 1;
            return remap;
        }

        // ---- attributes (names, external ids, unit) ------------------------

        /// Names an entity (an empty name removes it). Throws BRepError on a dead or invalid id.
        void setName(const ShapeId &s, std::string name)
        {
            check_alive(s);
            auto &tbl = m_names[slot(shape_type(s))];
            if (name.empty())
                tbl.erase(shape_index(s));
            else
                tbl.insert_or_assign(shape_index(s), std::move(name));
        }

        /// Name of an entity, empty if it has none. A copy: erase() and compact() move the names.
        [[nodiscard]] std::string name(const ShapeId &s) const
        {
            check_alive(s);
            const auto &tbl = m_names[slot(shape_type(s))];
            const auto it = tbl.find(shape_index(s));
            return it == tbl.end() ? std::string{} : it->second;
        }

        /// Identifier of the entity in an external source (e.g. the #id of a STEP instance); nullopt removes it.
        void setExternalId(const ShapeId &s, std::optional<std::int64_t> id)
        {
            check_alive(s);
            auto &tbl = m_external_ids[slot(shape_type(s))];
            if (id)
                tbl.insert_or_assign(shape_index(s), *id);
            else
                tbl.erase(shape_index(s));
        }

        [[nodiscard]] std::optional<std::int64_t> externalId(const ShapeId &s) const
        {
            check_alive(s);
            const auto &tbl = m_external_ids[slot(shape_type(s))];
            const auto it = tbl.find(shape_index(s));
            return it == tbl.end() ? std::nullopt : std::optional<std::int64_t>{it->second};
        }

        /// A new part key, unique in the model (see InstanceOf).
        [[nodiscard]] std::uint64_t newPart() noexcept { return m_next_part++; }

        /// The key the next newPart() gives: every key below it has been given.
        [[nodiscard]] std::uint64_t nextPart() const noexcept { return m_next_part; }

        /// Marks every key below `next` as given, as in the model a reader restores
        /// (gbs-io/brep_json.h): newPart() then gives `next` or more, setInstance() accepts them.
        void reservePartKeys(std::uint64_t next) noexcept { m_next_part = std::max(m_next_part, next); }

        /**
         * Gives back the keys from `next` on, `nextPart()` before an operation that failed once it
         * has erased what it added (the rollback of `read_step`): newPart() gives `next` again.
         * Throws when an instance of a living shape still uses one of these keys.
         */
        void releasePartKeys(std::uint64_t next)
        {
            next = std::max<std::uint64_t>(next, 1);
            if (next >= m_next_part)
                return;
            for (const auto &tbl : m_instances)
                for (const auto &[i, inst] : tbl)
                    if (inst.part >= next)
                        throw BRepError("releasePartKeys: a key is still used by an instance");
            m_next_part = next;
        }

        /// Records that a shape is an instance of a part, placed by `place`; nullopt removes it.
        void setInstance(const ShapeId &s, std::optional<InstanceOf<T>> inst)
        {
            check_alive(s);
            auto &tbl = m_instances[slot(shape_type(s))];
            if (inst)
            {
                if (inst->part == 0 || inst->part >= m_next_part)
                    throw BRepError("setInstance: part key not given by newPart()");
                tbl.insert_or_assign(shape_index(s), *inst);
            }
            else
                tbl.erase(shape_index(s));
        }

        /// Part of which the shape is an instance, and its placement, if recorded.
        [[nodiscard]] std::optional<InstanceOf<T>> instance(const ShapeId &s) const
        {
            check_alive(s);
            const auto &tbl = m_instances[slot(shape_type(s))];
            const auto it = tbl.find(shape_index(s));
            return it == tbl.end() ? std::nullopt : std::optional<InstanceOf<T>>{it->second};
        }

        /// Length of one model unit in millimetres (1 for millimetres, the default; 25.4 for inches).
        [[nodiscard]] T unitScale() const noexcept { return m_unit_scale; }

        /// Declares the model unit. Does not rescale the geometry: it records what the coordinates mean.
        void setUnitScale(T mm_per_unit)
        {
            if (!std::isfinite(mm_per_unit) || !(mm_per_unit > T(0)))
                throw BRepError("unit scale must be finite and > 0");
            m_unit_scale = mm_per_unit;
        }
    };

    // =========================================================================
    // Small helpers on usages
    // =========================================================================

    /// Vertex where the co-edge starts, its orientation taken into account.
    template <std::floating_point T>
    [[nodiscard]] auto coedge_start(const Model<T> &m, const CoEdge<T> &ce) -> VertexId
    {
        const auto &e = m.edge(ce.edge);
        return ce.orient == Orientation::Forward ? e.v1 : e.v2;
    }

    /// Vertex where the co-edge ends, its orientation taken into account.
    template <std::floating_point T>
    [[nodiscard]] auto coedge_end(const Model<T> &m, const CoEdge<T> &ce) -> VertexId
    {
        const auto &e = m.edge(ce.edge);
        return ce.orient == Orientation::Forward ? e.v2 : e.v1;
    }

    /// Point of the edge's 3D curve at parameter u; the point of its vertex for a degenerate edge (a pole).
    template <std::floating_point T>
    [[nodiscard]] auto edge_point(const Model<T> &m, EdgeId h, T u) -> point<T, 3>
    {
        const auto &e = m.edge(h);
        if (e.degenerate || !e.curve)
            return m.vertex(e.v1).pnt;
        return e.curve->value(u);
    }

    /// Point of a co-edge's pcurve at parameter t of the edge, orientation applied.
    /// A Reversed co-edge is traversed from u2 down to u1 as t grows from u1 to u2.
    template <std::floating_point T>
    [[nodiscard]] auto coedge_uv(const Model<T> &m, const CoEdge<T> &ce, T t) -> point<T, 2>
    {
        if (!ce.pcurve)
            throw BuildFailure({BuildErrc::MissingPCurve, "co-edge without pcurve", {ce.edge}});
        const auto &e = m.edge(ce.edge);
        const T u = ce.orient == Orientation::Forward ? t : e.u1 + e.u2 - t;
        return ce.pcurve->value(u);
    }

} // namespace gbs::brep

// Hash support so ids can key unordered containers.
template <gbs::brep::ShapeType K>
struct std::hash<gbs::brep::Id<K>>
{
    std::size_t operator()(const gbs::brep::Id<K> &h) const noexcept
    {
        return std::hash<std::uint32_t>{}(h.index) ^ (static_cast<std::size_t>(K) << 29);
    }
};
