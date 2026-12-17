#pragma once

/**
 * @file reader.h
 * @brief IGES reader: the geometry of an IGES file as gbs curves, surfaces, trimmed surfaces and points.
 *
 * Design: docs/sources/design/iges_reader.md.
 *
 * The entities of the file that are not physically dependent (DE status: subordinate 00, or 02, logically
 * dependent only, such as the members of a group) are read: curves (100, 102, 104
 * ellipse, 106 forms 11, 12, 13, 63, 110, 112, 126), surfaces (118 form 1, 120, 122, 128), trimmed surfaces
 * (144, the base surface with its boundaries 142), points (116, 106 forms 1 to 3). Entities of parameter
 * space (use 05) are only read through their parents. Every curve and surface is an exact NURBS
 * (gbs-io/iges/geometry.h), in the target unit (millimetre by default).
 *
 * Partial import: an entity that cannot be read is left out and reported (`failed`), an entity type
 * the reader does not translate too (`unsupported`); non geometric entities (annotations, properties,
 * colours, views, transformation matrices...) are counted in `ignored`. In strict mode the first entity
 * that cannot be read fails the reading; an unsupported type does not.
 *
 * Topology (the BREP entities 186, 514...) is not read: a 144 gives its surface and its boundary curves,
 * not a face of a gbs::brep::Model.
 */

#include <gbs-io/iges/file.h>
#include <gbs-io/iges/units.h>
#include <gbs-io/iges/geometry.h>

#include <cmath>
#include <expected>
#include <filesystem>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <string_view>
#include <unordered_set>
#include <vector>

namespace gbs::iges
{
    struct IgesReadOptions
    {
        /// Length of the target unit in millimetres (millimetre by default).
        std::optional<double> target_unit_mm{};
        /// Fail on the first entity that cannot be read (an unsupported type is reported, not fatal).
        bool strict{false};
        /// Read the blanked entities (DE status, blank 01) too.
        bool include_blanked{true};
        /// Read the physically dependent entities (DE status, subordinate 01 and 03) too, not only through their
        /// parents (the logically dependent ones, 02, are always read).
        bool include_dependent{false};
    };

    /// The entity of the file a result comes from.
    struct IgesSource
    {
        std::uint32_t de{}; ///< DE pointer (sequence number of its first directory entry line)
        int type{}, form{};
        std::string label;     ///< entity label (DE field 18)
        std::int32_t subscript{}; ///< entity subscript (DE field 19)
        std::string name;      ///< Name property (406 form 15), if any
    };

    /// An entity of the file that was not read, or read with a reservation.
    struct IgesIssue
    {
        std::uint32_t de{};
        int type{}, form{};
        std::string message;
    };

    struct IgesCurve
    {
        IgesSource source;
        std::shared_ptr<Curve<double, 3>> curve;
    };

    struct IgesSurface
    {
        IgesSource source;
        std::shared_ptr<Surface<double, 3>> surface;
    };

    struct IgesPoint
    {
        IgesSource source;
        point<double, 3> p;
    };

    struct IgesTrimmedSurface
    {
        IgesSource source;
        std::shared_ptr<Surface<double, 3>> surface;
        std::optional<IgesBoundary> outer; ///< nullopt: the natural bounds of the surface
        std::vector<IgesBoundary> holes;
        /// The parameters of `surface` are those of the IGES surface, in which the parameter space curves of the
        /// boundaries are given (false for a surface of revolution, or a surface built on an arc: angle and
        /// NURBS parameter agree at the knots only)
        bool parameter_space_exact{true};
    };

    struct IgesReadReport
    {
        GlobalSection global;
        std::string length_unit;   ///< unit of the file ("MM", "INCH"...)
        double length_factor{1.};  ///< factor applied to the lengths of the file
        std::size_t entities{};    ///< directory entries of the file
        std::size_t curves{}, surfaces{}, trimmed_surfaces{}, points{};
        std::vector<IgesIssue> unsupported; ///< entities of a type, or a form, the reader does not translate
        std::vector<IgesIssue> failed;      ///< entities that could not be read
        std::vector<IgesIssue> notes;       ///< entities read with a reservation (a line read as a segment...)
        std::map<int, std::size_t> ignored; ///< non geometric entities, by type
        std::vector<IgesError> warnings;    ///< inconsistencies of the file that did not prevent the reading
    };

    struct IgesReadResult
    {
        std::vector<IgesCurve> curves;
        std::vector<IgesSurface> surfaces;
        std::vector<IgesTrimmedSurface> trimmed_surfaces;
        std::vector<IgesPoint> points;
        IgesReadReport report;
    };

    namespace detail
    {
        /// Entity types without geometry to read: null, direction and matrix (read through their users),
        /// annotations, definitions of line fonts and text, colours, associativities, drawings, properties, views.
        inline bool ignored_type(int type)
        {
            switch (type)
            {
            case 0: case 123: case 124:
            case 202: case 204: case 206: case 208: case 210: case 212: case 213: case 214: case 216: case 218: case 220: case 222:
            case 228: case 230:
            case 304: case 310: case 312: case 314: case 316: case 320: case 322:
            case 402: case 404: case 406: case 410: case 412: case 414:
                return true;
            default:
                return false;
            }
        }

        struct StrictStop
        {
            IgesError error;
        };
    } // namespace detail

    /**
     * @brief Reads the geometry of an IGES file given as text.
     *
     * Errors that fail the whole reading: syntax error of the Global or Directory Entry section, binary or
     * compressed file, a target unit not positive, an unknown unit of the file in strict mode (millimetre
     * assumed otherwise, with a warning), and in strict mode the first entity that cannot be read.
     */
    [[nodiscard]] inline auto read_iges(std::string_view content, const IgesReadOptions &opts = {}) -> std::expected<IgesReadResult, IgesError>
    {
        auto file = parse_iges(content);
        if (!file)
            return std::unexpected(file.error());
        const auto &g = file->global();
        const double target = opts.target_unit_mm.value_or(1.);
        if (!(target > 0.) || !std::isfinite(target))
            return std::unexpected(IgesError{0, 0, Section::Global, "target unit must be positive"});

        IgesReadResult res;
        auto &rep = res.report;
        rep.global = g;
        rep.entities = file->size();
        rep.warnings.assign(file->warnings().begin(), file->warnings().end());
        auto unit = unit_mm_of_flag(g.units_flag, g.units_name);
        rep.length_unit = unit_name_of_flag(g.units_flag, g.units_name);
        if (!unit)
        {
            IgesError e{0, 0, Section::Global, "unknown unit (flag " + std::to_string(g.units_flag) + ", name '" + g.units_name + "')"};
            if (opts.strict)
                return std::unexpected(e);
            e.message += ": millimetre assumed";
            rep.warnings.push_back(e);
            unit = 1.;
            rep.length_unit = "MM";
        }
        rep.length_factor = *unit / target;

        GeometryReader geo{*file, rep.length_factor, g.resolution, opts.strict};
        auto issue = [](const EntityView &e, std::string msg) { return IgesIssue{e.de().de, e.type(), e.form(), std::move(msg)}; };
        auto source = [&](const EntityView &e) {
            IgesSource s{e.de().de, e.type(), e.form(), e.de().label, e.de().subscript, {}};
            if (auto n = geo.name(e.de().de))
                s.name = std::move(*n);
            return s;
        };
        auto fail = [&](const EntityView &e, std::string msg) {
            if (opts.strict)
                throw detail::StrictStop{IgesError{e.line(), 0, Section::Parameter,
                                                   "DE " + std::to_string(e.de().de) + " (type " + std::to_string(e.type()) + "): " + msg}};
            rep.failed.push_back(issue(e, std::move(msg)));
        };
        // once per entity: an entity not translated may be the child of several parents
        std::unordered_set<std::uint32_t> reported;
        auto unsupported = [&](const EntityView &e, std::string msg) {
            if (reported.insert(e.de().de).second)
                rep.unsupported.push_back(issue(e, std::move(msg)));
        };

        try
        {
            for (const auto e : file->entities())
            {
                const auto &de = e.de();
                // physically dependent (01, and 03: both physically and logically): read through the parent; logically
                // dependent only (02, e.g. a member of a group 402) is an entity of its own
                if ((de.subordinate & 1) != 0 && !opts.include_dependent)
                    continue;
                if (de.use == 5) // parameter space: read through its parent
                    continue;
                if (de.blank == 1 && !opts.include_blanked)
                    continue;
                if (detail::ignored_type(e.type()))
                {
                    ++rep.ignored[e.type()];
                    continue;
                }
                const int t = e.type();
                const bool points = t == 116 || (t == 106 && e.form() >= 1 && e.form() <= 3);
                if (!points && !GeometryReader::is_curve(t) && !GeometryReader::is_surface(t) && t != 144)
                {
                    unsupported(e, t == 142 ? "curve on a parametric surface outside a trimmed surface" : "entity type not supported");
                    continue;
                }
                if (!e.valid())
                {
                    fail(e, e.error());
                    continue;
                }
                try
                {
                    // (the geometry first: the source reads the name after the own parameters it counted)
                    if (t == 116)
                    {
                        const auto p = geo.point(de.de);
                        res.points.push_back({source(e), p});
                    }
                    else if (points)
                    {
                        auto pts = geo.points(de.de);
                        const auto s = source(e);
                        for (const auto &p : pts)
                            res.points.push_back({s, p});
                    }
                    else if (GeometryReader::is_curve(t))
                    {
                        auto c = geo.curve(de.de);
                        res.curves.push_back({source(e), std::move(c)});
                    }
                    else if (GeometryReader::is_surface(t))
                    {
                        auto s = geo.surface(de.de);
                        res.surfaces.push_back({source(e), std::move(s)});
                    }
                    else
                    {
                        auto ts = geo.trimmed_surface(de.de);
                        res.trimmed_surfaces.push_back({source(e), std::move(ts.surface), std::move(ts.outer), std::move(ts.holes), ts.parameter_space_exact});
                    }
                }
                catch (const IgesUnsupported &x)
                {
                    if (x.de() == de.de)
                        unsupported(e, x.what());
                    else
                    {
                        if (const auto c = file->find(x.de()))
                            unsupported(*c, x.what());
                        fail(e, std::string("unsupported entity: ") + x.what());
                    }
                }
                catch (const std::exception &x) // IgesEntityError, IgesAccessError, NURBS refused by gbs
                {
                    fail(e, x.what());
                }
            }
        }
        catch (const detail::StrictStop &s)
        {
            return std::unexpected(s.error);
        }
        for (const auto &n : geo.notes())
            rep.notes.push_back({n.de, n.type, file->find(n.de) ? file->find(n.de)->form() : 0, n.message});
        rep.curves = res.curves.size();
        rep.surfaces = res.surfaces.size();
        rep.trimmed_surfaces = res.trimmed_surfaces.size();
        rep.points = res.points.size();
        return res;
    }

    /// Reads an IGES file; see read_iges().
    [[nodiscard]] inline auto read_iges_file(const std::filesystem::path &path, const IgesReadOptions &opts = {}) -> std::expected<IgesReadResult, IgesError>
    {
        const auto content = gbs::read_text(path);
        if (!content)
            return std::unexpected(IgesError{0, 0, Section::Start, "cannot open " + gbs::utf8_string(path)});
        return read_iges(*content, opts);
    }
} // namespace gbs::iges
