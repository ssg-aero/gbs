#pragma once

/**
 * @file geometry.h
 * @brief Translation of IGES geometric entities into exact gbs NURBS.
 *
 * Design: docs/sources/design/iges_reader.md, sections 2.3 and 3.
 *
 * Every curve becomes an exact NURBS (BSCurve, or BSCurveRational when its weights differ) and every
 * surface an exact NURBS surface (BSSurface or BSSurfaceRational):
 *
 * | Entity | Conversion |
 * |---|---|
 * | 100 circular arc | rational quadratic arc (build_ellipse_arc), counterclockwise in its plane ZT |
 * | 102 composite curve | its segments joined (gbs::join), each starting where the previous one ends; its parameter from 0, the sum of the ranges of the segments |
 * | 104 conic arc, form 1 (ellipse) | rational quadratic arc; hyperbolas and parabolas unsupported |
 * | 106 copious data, forms 11, 12, 13, 63 | polyline of degree 1 (13: vectors ignored, 63 closed); forms 1-3: points |
 * | 110 line | segment of degree 1 on [0, 1] (forms 1 and 2, half-line and line, read as the segment) |
 * | 112 parametric spline | each cubic piece in Bezier form, joined at the breakpoints (exact) |
 * | 116 point | point |
 * | 118 ruled surface, form 1 | the rails on [0, 1], made compatible, degree 1 across; rails of different weights put on their common denominator w1 w2 (degree 2p along them) so that v is exact |
 * | 120 surface of revolution | rational revolution (build_revolution), u along the generatrix, v the rotation |
 * | 122 tabulated cylinder | linear extrusion (build_extrusion), u the directrix on [0, 1], v on [0, 1] |
 * | 124 transformation matrix | applied to the homogeneous poles; chained 124 composed |
 * | 126, 128 rational B-splines | exact; unclamped (periodic) knot vectors clamped, the domain [V0, V1] trimmed ([V0, V1] empty or outside the knots: the whole domain, a note); a knot of multiplicity p + 1 inside the domain (a curve or a surface in two pieces) kept |
 * | 142, 144 trimmed surface | the base surface and its boundaries, model space and parameter space curves |
 *
 * Coordinates are read in the unit of the file and converted by the length factor (file unit -> target
 * unit) once a curve or a surface is placed in model space: parameter space curves (the BPTR curves of a
 * 142, 2D in the parameters of their surface) are not converted, nor are knots, weights, angles and the
 * rotations of the 124 matrices.
 *
 * A transformation matrix (DE field 7) maps the definition space of an entity into that of its parent, or
 * into model space for an independent entity: the matrix of a child applies first, then that of its parent
 * (a segment of a 102, the generatrix of a 120, the boundaries of a 144). Parameter space curves only take
 * their own matrices.
 *
 * Errors, thrown for one entity: IgesUnsupported for a valid entity the reader does not translate,
 * IgesEntityError for invalid content; IgesAccessError (gbs-io/iges/file.h) for a parameter of the wrong
 * kind or a dangling pointer, std::invalid_argument for a NURBS refused by gbs.
 */

#include <gbs-io/iges/file.h>
#include <gbs-io/nurbs_clamp.h>
#include <gbs/bscurve.h>
#include <gbs/bssurf.h>
#include <gbs/bsctools.h>
#include <gbs/bselementary.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <memory>
#include <numbers>
#include <optional>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace gbs::iges
{
    using Real = double;
    template <std::size_t dim>
    using Point = point<Real, dim>;

    /// Content of an entity that cannot be translated (invalid parameters, curve segments not connected...).
    class IgesEntityError : public std::runtime_error
    {
        std::uint32_t de_;
        int type_;

    public:
        IgesEntityError(std::uint32_t de, int type, const std::string &what)
            : std::runtime_error{"DE " + std::to_string(de) + " (type " + std::to_string(type) + "): " + what}, de_{de}, type_{type} {}
        [[nodiscard]] std::uint32_t de() const noexcept { return de_; }
        [[nodiscard]] int type() const noexcept { return type_; }
    };

    /// A valid IGES entity that the reader does not translate (a 190 plane, a hyperbola...).
    class IgesUnsupported : public IgesEntityError
    {
        int form_;

    public:
        IgesUnsupported(std::uint32_t de, int type, int form, const std::string &what = "entity type not supported")
            : IgesEntityError{de, type, what}, form_{form} {}
        [[nodiscard]] int form() const noexcept { return form_; }
    };

    /// Affine map x -> R x + t (a 124 transformation matrix, or several composed).
    struct Transform
    {
        std::array<std::array<Real, 3>, 3> r{{{1., 0., 0.}, {0., 1., 0.}, {0., 0., 1.}}};
        Point<3> t{};

        [[nodiscard]] bool identity() const
        {
            return t == Point<3>{} && r == std::array<std::array<Real, 3>, 3>{{{1., 0., 0.}, {0., 1., 0.}, {0., 0., 1.}}};
        }
        [[nodiscard]] Point<3> linear(const Point<3> &x) const
        {
            Point<3> y{};
            for (std::size_t i = 0; i < 3; ++i)
                y[i] = r[i][0] * x[0] + r[i][1] * x[1] + r[i][2] * x[2];
            return y;
        }
        [[nodiscard]] Point<3> operator()(const Point<3> &x) const
        {
            auto y = linear(x);
            for (std::size_t i = 0; i < 3; ++i)
                y[i] += t[i];
            return y;
        }
        /// this after b: x -> this(b(x))
        [[nodiscard]] Transform operator*(const Transform &b) const
        {
            Transform c;
            for (std::size_t i = 0; i < 3; ++i)
                for (std::size_t j = 0; j < 3; ++j)
                    c.r[i][j] = r[i][0] * b.r[0][j] + r[i][1] * b.r[1][j] + r[i][2] * b.r[2][j];
            c.t = (*this)(b.t);
            return c;
        }
    };

    /// Curves are worked on as rational NURBS in 3D (homogeneous poles), surfaces too.
    using Nurbs = BSCurveRational<Real, 3>;
    using NurbsSurface = BSSurfaceRational<Real, 3>;

    namespace detail
    {
        using HPole = std::array<Real, 4>;

        inline void transform_poles(std::vector<HPole> &poles, const Transform &m)
        {
            for (auto &h : poles)
            {
                const auto y = m.linear({h[0], h[1], h[2]});
                for (std::size_t i = 0; i < 3; ++i)
                    h[i] = y[i] + m.t[i] * h[3]; // homogeneous: w (R x + t)
            }
        }

        inline void scale_poles(std::vector<HPole> &poles, Real s)
        {
            for (auto &h : poles)
                for (std::size_t i = 0; i < 3; ++i)
                    h[i] *= s;
        }

        /// The curve mapped by m then scaled by s.
        inline Nurbs placed(const Nurbs &c, const Transform &m, Real s = 1.)
        {
            if (m.identity() && s == 1.)
                return c;
            auto poles = c.poles();
            transform_poles(poles, m);
            if (s != 1.)
                scale_poles(poles, s);
            return Nurbs{poles, c.knotsFlats(), c.degree()};
        }

        inline NurbsSurface placed(const NurbsSurface &c, const Transform &m, Real s = 1.)
        {
            if (m.identity() && s == 1.)
                return c;
            auto poles = c.poles();
            transform_poles(poles, m);
            if (s != 1.)
                scale_poles(poles, s);
            return NurbsSurface{poles, c.knotsFlatsU(), c.knotsFlatsV(), c.degreeU(), c.degreeV()};
        }

        /// True if all the weights of the homogeneous poles are equal (the NURBS is polynomial).
        inline bool equal_weights(const std::vector<HPole> &poles)
        {
            const Real w0 = poles.front()[3];
            return std::ranges::all_of(poles, [&](const HPole &h) { return std::abs(h[3] - w0) <= 4. * std::numeric_limits<Real>::epsilon() * std::abs(w0); });
        }

        /// BSCurve when the weights are equal, BSCurveRational otherwise.
        inline std::shared_ptr<Curve<Real, 3>> simplified(const Nurbs &c)
        {
            if (!equal_weights(c.poles()))
                return std::make_shared<Nurbs>(c);
            points_vector<Real, 3> p;
            p.reserve(c.poles().size());
            for (const auto &h : c.poles())
                p.push_back({h[0] / h[3], h[1] / h[3], h[2] / h[3]});
            return std::make_shared<BSCurve<Real, 3>>(p, c.knotsFlats(), c.degree());
        }

        /// The 2D curve (x, y) of a curve of parameter space; `z` receives the largest |z| of its poles.
        inline std::shared_ptr<Curve<Real, 2>> to_2d(const Nurbs &c, Real &z)
        {
            z = 0.;
            for (const auto &h : c.poles())
                z = std::max(z, std::abs(h[2] / h[3]));
            if (equal_weights(c.poles()))
            {
                points_vector<Real, 2> p;
                for (const auto &h : c.poles())
                    p.push_back({h[0] / h[3], h[1] / h[3]});
                return std::make_shared<BSCurve<Real, 2>>(p, c.knotsFlats(), c.degree());
            }
            std::vector<std::array<Real, 3>> p;
            for (const auto &h : c.poles())
                p.push_back({h[0], h[1], h[3]});
            return std::make_shared<BSCurveRational<Real, 2>>(p, c.knotsFlats(), c.degree());
        }

        inline std::shared_ptr<Surface<Real, 3>> simplified(const NurbsSurface &s)
        {
            if (!equal_weights(s.poles()))
                return std::make_shared<NurbsSurface>(s);
            points_vector<Real, 3> p;
            p.reserve(s.poles().size());
            for (const auto &h : s.poles())
                p.push_back({h[0] / h[3], h[1] / h[3], h[2] / h[3]});
            return std::make_shared<BSSurface<Real, 3>>(p, s.knotsFlatsU(), s.knotsFlatsV(), s.degreeU(), s.degreeV());
        }

        /// Relative tolerance of the comparisons of parameters (knots, trimming bounds).
        constexpr Real param_eps = 1e-12;

        /**
         * The homogeneous poles of c multiplied by the weight function of w (c and w on the same knots and
         * degree p): the same curve, of degree 2p, whose weight function is w1 w2. Built segment by segment
         * in Bezier form (product of Bernstein polynomials), the interior knots of multiplicity 2p, or
         * 2p + 1 where the curves break (a knot of multiplicity p + 1). nullopt if the knots of c and w differ
         * or are refused by `bezier_segments`.
         */
        inline std::optional<Nurbs> times_weight(const Nurbs &c, const Nurbs &w)
        {
            const auto p = c.degree();
            const auto &k = c.knotsFlats();
            if (w.degree() != p || w.knotsFlats() != k)
                return std::nullopt;
            std::vector<std::array<Real, 1>> ws;
            for (const auto &h : w.poles())
                ws.push_back({h[3]});
            using Segments = decltype(bezier_segments(k, c.poles(), p));
            using WeightSegments = decltype(bezier_segments(k, ws, p));
            Segments a;
            WeightSegments b;
            try
            {
                a = bezier_segments(k, c.poles(), p);
                b = bezier_segments(k, ws, p);
            }
            catch (const std::invalid_argument &)
            {
                return std::nullopt; // knots that gbs refuses: the caller keeps the rails as they are, with a note
            }
            const auto [U, M] = knots_and_mults(k);
            const auto q = 2 * p;
            auto binomial = [](std::size_t n, std::size_t r) {
                Real x = 1.;
                for (std::size_t i = 1; i <= r; ++i)
                    x = x * Real(n - r + i) / Real(i);
                return x;
            };
            std::vector<HPole> poles;
            std::vector<Real> kq(q + 1, k.front());
            for (std::size_t s = 0; s < a.size(); ++s)
            {
                // U[s] starts the segment s: a break there if its multiplicity is p + 1
                const bool is_break = s > 0 && M[s] > p;
                if (s > 0)
                    kq.insert(kq.end(), is_break ? q + 1 : q, U[s]);
                // the first pole of a segment is the last of the previous one, except after a break
                for (std::size_t m = (s == 0 || is_break) ? 0 : 1; m <= q; ++m)
                {
                    HPole h{};
                    for (std::size_t i = m > p ? m - p : 0; i <= std::min(p, m); ++i)
                    {
                        const Real f = binomial(p, i) * binomial(p, m - i) / binomial(q, m) * b[s].first[m - i][0];
                        for (std::size_t d = 0; d < 4; ++d)
                            h[d] += f * a[s].first[i][d];
                    }
                    poles.push_back(h);
                }
            }
            kq.insert(kq.end(), q + 1, k.back());
            return Nurbs{poles, kq, q};
        }

        /// Line of degree 1 on [0, 1] from a to b.
        inline Nurbs segment(const Point<3> &a, const Point<3> &b)
        {
            return Nurbs{std::vector<HPole>{{a[0], a[1], a[2], 1.}, {b[0], b[1], b[2], 1.}}, std::vector<Real>{0., 0., 1., 1.}, 1};
        }
    } // namespace detail

    /// One boundary (142 curve on a parametric surface) of a trimmed surface.
    struct IgesBoundary
    {
        std::uint32_t de{};                                           ///< DE of the 142
        std::vector<std::shared_ptr<Curve<Real, 3>>> model_space;     ///< its model space curve (CPTR), one per segment, in order
        std::vector<std::shared_ptr<Curve<Real, 2>>> parameter_space; ///< its parameter space curve (BPTR), likewise; empty if absent
        int preference{};                                             ///< PREF: 0 unspecified, 1 parameter space, 2 model space, 3 both
    };

    /// Note on an entity that was read with a reservation (a line read as a segment, a curve not exact...).
    struct GeometryNote
    {
        std::uint32_t de{};
        int type{};
        std::string message;
    };

    /**
     * @brief Translates the geometric entities of an IGES file into gbs NURBS.
     *
     * The NURBS of an entity in its own definition space (its 124 applied, in the unit of the file) is
     * cached by DE; curve(), surface() and point() place it into model space (the matrices of its parents,
     * the length factor), parameter_curve() reads a curve of parameter space.
     */
    class GeometryReader
    {
        struct LocalCurve
        {
            Nurbs c;
            bool exact_parameter{true}; ///< the NURBS parameter is the IGES parameter of the entity
        };
        struct LocalSurface
        {
            NurbsSurface s;
            bool exact_parameter{true};
        };

        const IgesFile &f_;
        Real length_;     ///< file unit -> target unit
        Real resolution_; ///< of the file, in its unit
        bool strict_;     ///< a boundary curve that cannot be read fails its 144 (otherwise a note)
        std::unordered_map<std::uint32_t, LocalCurve> curves_;
        std::unordered_map<std::uint32_t, LocalSurface> surfaces_;
        std::unordered_map<std::uint32_t, Transform> transforms_;
        std::unordered_map<std::uint32_t, std::size_t> own_;
        std::unordered_set<std::uint32_t> reading_;
        std::vector<GeometryNote> notes_;
        std::unordered_set<std::string> noted_;

        // Marks an entity as being read while it lives: reading it again before the end is a cycle. Every
        // recursion of the reader (matrices of matrices, segments of composites, curves of surfaces, boundaries)
        // goes through it: the number of entities being read bounds the depth of the stack.
        class Reading
        {
            std::unordered_set<std::uint32_t> &set_;
            std::uint32_t de_;

        public:
            Reading(std::unordered_set<std::uint32_t> &set, const EntityView &e) : set_{set}, de_{e.de().de}
            {
                if (set_.size() >= max_depth)
                    throw IgesEntityError(de_, e.type(), "entities nested deeper than " + std::to_string(max_depth) + " levels");
                if (!set_.insert(de_).second)
                    throw IgesEntityError(de_, e.type(), "cyclic reference");
            }
            ~Reading() { set_.erase(de_); }
            Reading(const Reading &) = delete;
            Reading &operator=(const Reading &) = delete;
        };

        [[noreturn]] static void fail(const EntityView &e, const std::string &what) { throw IgesEntityError(e.de().de, e.type(), what); }
        [[noreturn]] static void unsupported(const EntityView &e, const std::string &what = "entity type not supported")
        {
            throw IgesUnsupported(e.de().de, e.type(), e.form(), what);
        }
        // a note once per entity and message (an entity may be read several times: a 102 as a curve and as segments)
        void note(const EntityView &e, std::string what)
        {
            if (noted_.insert(std::to_string(e.de().de) + ':' + what).second)
                notes_.push_back({e.de().de, e.type(), std::move(what)});
        }

        /// A count read from a parameter, positive and not absurd for the size of the entity.
        static std::size_t count(const EntityView &e, std::size_t k, std::int64_t min, const char *what)
        {
            const auto v = e.at(k).as_int();
            if (v < min || v > std::int64_t(e.size()) + 16)
                fail(e, std::string("invalid ") + what + " " + std::to_string(v));
            return std::size_t(v);
        }

        Point<3> xyz(const EntityView &e, std::size_t k) const { return {e.at(k).as_real(), e.at(k + 1).as_real(), e.at(k + 2).as_real()}; }

    public:
        /// Depth of nesting of entities (matrices of matrices, composites of composites...) beyond which an
        /// entity fails: bounds the recursion of the reader on a hostile file.
        static constexpr std::size_t max_depth = 256;
        /// Largest degree of a B-spline read (126, 128): bounds the cost of a hostile file.
        static constexpr std::int64_t max_degree = 50;
        /// An arc (100, 104) whose start and end are closer than this times its radius is a full turn: relative to
        /// the radius only (not the resolution of the file, under which a small arc may have its chord), and loose
        /// enough for a full circle written with 7 digits (an arc of less than 1e-6 rad is not a real arc).
        static constexpr Real full_turn_eps = 1e-6;
        /// Tolerance on the angles of a 120 beyond a full turn (angles written with 7 digits: 6.283186).
        static constexpr Real full_turn_angle_eps = 1e-6;
        /// Largest number of poles of a joined curve (102): a 102 may list the same closed 102 twice, and so on,
        /// which doubles the poles at each level (2^40 at 40 levels for a file of 10 KB). A million poles (32 MB)
        /// is far beyond the composite curves of real files (a few thousand segments of a few poles).
        static constexpr std::size_t max_composite_poles = 1'000'000;
        /// Connection of the segments of a 102 and of the pieces of a 112: distance up to the resolution of the
        /// file, or this times the size of the coordinates (values written with 7 digits)...
        static constexpr Real connection_eps = 1e-6;
        /// ...with a note for a 112 above this times the size of the coordinates (its pieces are C0 by definition,
        /// a gap is the rounding of the coefficients).
        static constexpr Real connection_note_eps = 1e-9;

        /// `length_factor`: file unit -> target unit; `resolution`: of the file, in its unit (tolerance of the
        /// connection of curve segments); `strict`: a boundary curve (142) that cannot be read fails its trimmed
        /// surface, instead of a note when the other representation of the boundary can be read.
        GeometryReader(const IgesFile &f, Real length_factor, Real resolution = 0., bool strict = false)
            : f_{f}, length_{length_factor}, resolution_{std::max(resolution, 0.)}, strict_{strict} {}

        [[nodiscard]] const IgesFile &file() const noexcept { return f_; }
        [[nodiscard]] Real length_factor() const noexcept { return length_; }
        [[nodiscard]] const std::vector<GeometryNote> &notes() const noexcept { return notes_; }
        /// Number of own parameters of an entity read (before its additional pointers), if known.
        [[nodiscard]] std::optional<std::size_t> own_parameters(std::uint32_t de) const
        {
            const auto it = own_.find(de);
            return it == own_.end() ? std::nullopt : std::optional{it->second};
        }

        /// Entity types this reader translates into a curve (106: forms 11, 12, 13 and 63).
        static bool is_curve(int type) { return type == 100 || type == 102 || type == 104 || type == 106 || type == 110 || type == 112 || type == 126; }
        static bool is_surface(int type) { return type == 118 || type == 120 || type == 122 || type == 128; }

        // ---- transformations --------------------------------------------------------

        /// The 124 at `de`, composed with the matrices it points to in turn.
        const Transform &transform(std::uint32_t de)
        {
            if (const auto it = transforms_.find(de); it != transforms_.end())
                return it->second;
            const auto e = f_.entity(de);
            if (e.type() != 124)
                fail(e, "transformation matrix pointer to an entity of type " + std::to_string(e.type()));
            const Reading guard{reading_, e};
            Transform m;
            for (std::size_t i = 0; i < 3; ++i)
            {
                for (std::size_t j = 0; j < 3; ++j)
                    m.r[i][j] = e.at(4 * i + j + 1).as_real();
                m.t[i] = e.at(4 * i + 4).as_real();
            }
            own_[de] = 12;
            if (e.de().transform)
                m = transform(e.de().transform) * m;
            return transforms_.emplace(de, m).first->second;
        }

        /// Matrix of an entity (its DE field 7), identity if none.
        Transform own_transform(const EntityView &e) { return e.de().transform ? transform(e.de().transform) : Transform{}; }

        // ---- local geometry (definition space, file unit) ------------------------------

        /// Curve of any supported type, its own matrix applied, in the unit of the file.
        const LocalCurve &local_curve(std::uint32_t de)
        {
            if (const auto it = curves_.find(de); it != curves_.end())
                return it->second;
            const auto e = f_.entity(de);
            const Reading guard{reading_, e};
            auto c = read_curve(e);
            c.c = detail::placed(c.c, own_transform(e));
            return curves_.emplace(de, std::move(c)).first->second;
        }

        /// Surface of any supported type, its own matrix applied, in the unit of the file.
        const LocalSurface &local_surface(std::uint32_t de)
        {
            if (const auto it = surfaces_.find(de); it != surfaces_.end())
                return it->second;
            const auto e = f_.entity(de);
            const Reading guard{reading_, e};
            auto s = read_surface(e);
            s.s = detail::placed(s.s, own_transform(e));
            return surfaces_.emplace(de, std::move(s)).first->second;
        }

        // ---- model space -----------------------------------------------------------------

        /// Curve in model space, in the target unit: its matrix, then `parent` (the matrices of its parents).
        std::shared_ptr<Curve<Real, 3>> curve(std::uint32_t de, const Transform &parent = {})
        {
            return detail::simplified(detail::placed(local_curve(de).c, parent, length_));
        }

        /// The segments of a curve in model space: those of a 102, or the curve itself.
        std::vector<std::shared_ptr<Curve<Real, 3>>> curve_segments(std::uint32_t de, const Transform &parent = {})
        {
            const auto e = f_.entity(de);
            if (e.type() != 102)
                return {curve(de, parent)};
            const auto m = parent * own_transform(e);
            std::vector<std::shared_ptr<Curve<Real, 3>>> r;
            for (const auto s : composite_segments(e))
                r.push_back(curve(s, m));
            return r;
        }

        /// Surface in model space, in the target unit.
        std::shared_ptr<Surface<Real, 3>> surface(std::uint32_t de, const Transform &parent = {})
        {
            return detail::simplified(detail::placed(local_surface(de).s, parent, length_));
        }

        /// A 116 point in model space, in the target unit.
        Point<3> point(std::uint32_t de, const Transform &parent = {})
        {
            const auto e = f_.entity(de);
            if (e.type() != 116)
                unsupported(e, "a point is expected");
            own_[de] = 4;
            auto p = (parent * own_transform(e))(xyz(e, 1));
            for (auto &x : p)
                x *= length_;
            return p;
        }

        /// The points of a 106 copious data of form 1, 2 or 3, in model space, in the target unit.
        std::vector<Point<3>> points(std::uint32_t de, const Transform &parent = {})
        {
            const auto e = f_.entity(de);
            if (e.type() != 106 || e.form() < 1 || e.form() > 3)
                unsupported(e, "copious data of forms 1, 2 or 3 expected");
            auto pts = copious_points(e);
            const auto m = parent * own_transform(e);
            for (auto &p : pts)
            {
                p = m(p);
                for (auto &x : p)
                    x *= length_;
            }
            return pts;
        }

        // ---- parameter space -------------------------------------------------------------

        /// Curve of parameter space (2D, no unit conversion, its own matrices only).
        std::shared_ptr<Curve<Real, 2>> parameter_curve(std::uint32_t de)
        {
            return parameter_curve_of(local_curve(de).c, f_.entity(de));
        }

        /// The segments of a curve of parameter space: those of a 102, or the curve itself.
        std::vector<std::shared_ptr<Curve<Real, 2>>> parameter_segments(std::uint32_t de)
        {
            const auto e = f_.entity(de);
            if (e.type() != 102)
                return {parameter_curve(de)};
            const auto m = own_transform(e);
            std::vector<std::shared_ptr<Curve<Real, 2>>> r;
            for (const auto s : composite_segments(e))
                r.push_back(parameter_curve_of(detail::placed(local_curve(s).c, m), f_.entity(s)));
            return r;
        }

        // ---- trimmed surfaces ------------------------------------------------------------

        struct TrimmedSurface
        {
            std::shared_ptr<Surface<Real, 3>> surface;
            std::optional<IgesBoundary> outer; ///< nullopt: the natural bounds of the surface
            std::vector<IgesBoundary> holes;
            bool parameter_space_exact{true}; ///< the parameters of `surface` are those of the IGES surface
        };

        /// A 144 trimmed parametric surface: its base surface and its boundaries, in model space.
        TrimmedSurface trimmed_surface(std::uint32_t de)
        {
            const auto e = f_.entity(de);
            if (e.type() != 144)
                unsupported(e, "a trimmed surface is expected");
            const Reading guard{reading_, e};
            const auto pts = e.at(1).as_pointer();
            const auto n1 = e.at(2).as_int();
            const auto n2 = count(e, 3, 0, "number of inner boundaries");
            const auto pto = e[4].as_pointer();
            own_[de] = 4 + n2;
            const auto m = own_transform(e);
            TrimmedSurface r;
            r.surface = surface(pts, m);
            r.parameter_space_exact = local_surface(pts).exact_parameter;
            if (n1 != 0)
            {
                if (pto == 0)
                    fail(e, "outer boundary flagged but not given");
                r.outer = boundary(pto, m);
            }
            for (std::size_t k = 0; k < n2; ++k)
                r.holes.push_back(boundary(e.at(5 + k).as_pointer(), m));
            const bool parameter_curves = (r.outer && !r.outer->parameter_space.empty()) ||
                                          std::ranges::any_of(r.holes, [](const auto &b) { return !b.parameter_space.empty(); });
            if (!r.parameter_space_exact && parameter_curves)
                note(e, "the parameters of the base surface differ from those of IGES (angle of a revolution or of an arc): its parameter space "
                        "curves are given in the IGES parameters, prefer the model space curves");
            return r;
        }

        /// The name of an entity from a Name property (406 form 15) among its additional pointers, if any. Never
        /// throws: additional pointers that cannot be read leave the entity without a name (and a note), its
        /// geometry is not lost for them.
        std::optional<std::string> name(std::uint32_t de)
        {
            const auto own = own_parameters(de);
            const auto e = f_.find(de);
            if (!own || !e || !e->valid())
                return std::nullopt;
            try
            {
                for (const auto p : e->additional(*own).properties)
                    if (const auto pe = f_.find(p); pe && pe->valid() && pe->type() == 406 && pe->form() == 15 && (*pe)[2].kind() == ParamKind::String)
                        return std::string((*pe)[2].as_string());
            }
            catch (const std::exception &x)
            {
                note(*e, std::string("additional pointers not read (no name): ") + x.what());
            }
            return std::nullopt;
        }

    private:
        IgesBoundary boundary(std::uint32_t de, const Transform &parent)
        {
            const auto e = f_.entity(de);
            if (e.type() != 142)
                unsupported(e, "a curve on a parametric surface (142) is expected as boundary");
            IgesBoundary b{.de = de};
            const auto bptr = e.at(3).as_pointer(), cptr = e.at(4).as_pointer();
            b.preference = int(e[5].as_int());
            own_[de] = 5;
            const auto m = parent * own_transform(e);
            // strict: the failure of either curve fails the boundary (and its 144)
            if (cptr)
                try
                {
                    b.model_space = curve_segments(cptr, m);
                }
                catch (const std::exception &x)
                {
                    if (strict_)
                        throw;
                    note(e, std::string("model space curve not read: ") + x.what());
                }
            if (bptr)
                try
                {
                    b.parameter_space = parameter_segments(bptr);
                }
                catch (const std::exception &x)
                {
                    if (strict_)
                        throw;
                    note(e, std::string("parameter space curve not read: ") + x.what());
                }
            if (b.model_space.empty() && b.parameter_space.empty())
                fail(e, "boundary without a model space nor a parameter space curve that could be read");
            return b;
        }

        std::shared_ptr<Curve<Real, 2>> parameter_curve_of(const Nurbs &c, const EntityView &e)
        {
            Real z{};
            auto r = detail::to_2d(c, z);
            if (z > 1e-9 * std::max<Real>(1., norm(c.begin())))
                note(e, "parameter space curve with z = " + std::to_string(z) + ": z dropped");
            return r;
        }

        /// The curve segments of a 102. A point (116) among them is allowed by IGES (a zero length segment
        /// marking a vertex) and skipped, with a note.
        std::vector<std::uint32_t> composite_segments(const EntityView &e)
        {
            const auto n = count(e, 1, 1, "number of segments");
            own_[e.de().de] = 1 + n;
            std::vector<std::uint32_t> r;
            std::size_t points = 0;
            for (std::size_t k = 0; k < n; ++k)
            {
                const auto p = e.at(2 + k).as_pointer();
                if (f_.entity(p).type() == 116)
                    ++points;
                else
                    r.push_back(p);
            }
            if (points)
                note(e, std::to_string(points) + " point constituent(s) (116) skipped");
            if (r.empty())
                fail(e, "composite curve without a curve segment");
            return r;
        }

        LocalCurve read_curve(const EntityView &e)
        {
            switch (e.type())
            {
            case 100: return {read_arc(e), false};
            case 102: return read_composite(e);
            case 104: return {read_conic(e), false};
            case 106: return {read_copious(e), false};
            case 110: return {read_line(e), true};
            case 112: return {read_spline(e), true};
            case 126: return {read_bspline_curve(e), true};
            default: unsupported(e);
            }
        }

        LocalSurface read_surface(const EntityView &e)
        {
            switch (e.type())
            {
            case 118: return read_ruled(e);
            case 120: return read_revolution(e);
            case 122: return read_tabulated(e);
            case 128: return {read_bspline_surface(e), true};
            default: unsupported(e);
            }
        }

        // 100: ZT, X1, Y1 (center), X2, Y2 (start), X3, Y3 (end), counterclockwise
        Nurbs read_arc(const EntityView &e)
        {
            own_[e.de().de] = 7;
            const Real zt = e.at(1).as_real();
            const Point<2> c{e.at(2).as_real(), e.at(3).as_real()}, s{e.at(4).as_real(), e.at(5).as_real()}, t{e.at(6).as_real(), e.at(7).as_real()};
            const Real r = distance(c, s);
            if (!(r > 0.) || !std::isfinite(r))
                fail(e, "circular arc of null radius");
            if (std::abs(distance(c, t) - r) > std::max(resolution_, 1e-6 * r))
                note(e, "end point of the arc off its circle (" + std::to_string(distance(c, t)) + " from the center, radius " + std::to_string(r) + ")");
            const Real a1 = std::atan2(s[1] - c[1], s[0] - c[0]);
            Real a2 = std::atan2(t[1] - c[1], t[0] - c[0]);
            // full circle: start and end equal, relative to the radius only (a small arc may have a chord under the
            // resolution of the file, and stays an arc)
            if (distance(s, t) <= full_turn_eps * r)
                a2 = a1 + 2. * std::numbers::pi;
            else
                while (a2 <= a1)
                    a2 += 2. * std::numbers::pi;
            return build_ellipse_arc<Real, 3>(r, r, a1, a2, Point<3>{c[0], c[1], zt}, Point<3>{1., 0., 0.}, Point<3>{0., 1., 0.});
        }

        // 104: A, B, C, D, E, F, ZT, X1, Y1, X2, Y2; an ellipse in standard position (A x^2 + C y^2 + F = 0)
        Nurbs read_conic(const EntityView &e)
        {
            own_[e.de().de] = 11;
            const Real A = e.at(1).as_real(), B = e.at(2).as_real(), C = e.at(3).as_real(), D = e.at(4).as_real(), E = e.at(5).as_real(),
                       F = e.at(6).as_real(), zt = e.at(7).as_real();
            const Real big = std::max({std::abs(A), std::abs(C), std::abs(F)});
            const bool ellipse = A * C > 0. && std::abs(B) <= 1e-12 * big;
            if (e.form() == 2 || e.form() == 3 || !ellipse)
                unsupported(e, e.form() == 2 ? "hyperbola" : e.form() == 3 ? "parabola" : "conic arc other than an ellipse");
            if (std::abs(D) > 1e-12 * big || std::abs(E) > 1e-12 * big)
                unsupported(e, "ellipse not in standard position (D, E not null)");
            const Real a2 = -F / A, b2 = -F / C;
            if (!(a2 > 0.) || !(b2 > 0.))
                fail(e, "imaginary ellipse");
            const Real a = std::sqrt(a2), b = std::sqrt(b2);
            const Point<2> s{e.at(8).as_real(), e.at(9).as_real()}, t{e.at(10).as_real(), e.at(11).as_real()};
            const Real t1 = std::atan2(s[1] / b, s[0] / a);
            Real t2 = std::atan2(t[1] / b, t[0] / a);
            if (distance(s, t) <= full_turn_eps * std::min(a, b)) // full ellipse (as for 100: relative to its size only)
                t2 = t1 + 2. * std::numbers::pi;
            else
                while (t2 <= t1)
                    t2 += 2. * std::numbers::pi;
            return build_ellipse_arc<Real, 3>(a, b, t1, t2, Point<3>{0., 0., zt}, Point<3>{1., 0., 0.}, Point<3>{0., 1., 0.});
        }

        // 106: IP, N, then (IP = 1) ZT and N (x, y), (IP = 2) N (x, y, z), (IP = 3) N (x, y, z, i, j, k)
        std::vector<Point<3>> copious_points(const EntityView &e)
        {
            const auto ip = e.at(1).as_int();
            const auto n = count(e, 2, 1, "number of points");
            std::vector<Point<3>> pts;
            pts.reserve(n);
            if (ip == 1)
            {
                own_[e.de().de] = 3 + 2 * n;
                const Real zt = e.at(3).as_real();
                for (std::size_t k = 0; k < n; ++k)
                    pts.push_back({e.at(4 + 2 * k).as_real(), e.at(5 + 2 * k).as_real(), zt});
            }
            else if (ip == 2 || ip == 3)
            {
                const std::size_t stride = ip == 2 ? 3 : 6;
                own_[e.de().de] = 2 + stride * n;
                for (std::size_t k = 0; k < n; ++k)
                    pts.push_back(xyz(e, 3 + stride * k));
            }
            else
                fail(e, "invalid interpretation flag " + std::to_string(ip));
            return pts;
        }

        Nurbs read_copious(const EntityView &e)
        {
            // 13: linear path with vectors, read as 12 (the vectors ignored)
            if (e.form() != 11 && e.form() != 12 && e.form() != 13 && e.form() != 63)
                unsupported(e, "copious data of form " + std::to_string(e.form()) + " (forms 11 to 13 and 63 are read as curves, 1 to 3 as points)");
            auto pts = copious_points(e);
            if (e.form() == 63 && distance(pts.front(), pts.back()) > 0.)
                pts.push_back(pts.front()); // closed planar curve
            if (pts.size() < 2)
                fail(e, "linear path of less than two points");
            std::vector<detail::HPole> poles;
            std::vector<Real> k{0.};
            for (std::size_t i = 0; i < pts.size(); ++i)
            {
                poles.push_back({pts[i][0], pts[i][1], pts[i][2], 1.});
                k.push_back(Real(i));
            }
            k.push_back(Real(pts.size() - 1));
            return Nurbs{poles, k, 1};
        }

        // 110: X1, Y1, Z1, X2, Y2, Z2, on [0, 1]
        Nurbs read_line(const EntityView &e)
        {
            own_[e.de().de] = 6;
            const auto a = xyz(e, 1), b = xyz(e, 4);
            if (!(distance(a, b) > 0.))
                fail(e, "line of null length");
            if (e.form() == 1 || e.form() == 2)
                note(e, std::string(e.form() == 1 ? "semi-bounded" : "unbounded") + " line read as the segment from its first to its second point");
            return detail::segment(a, b);
        }

        // 112: CTYPE, H, NDIM, N, T(1..N+1), then for each segment AX, BX, CX, DX, AY ... DZ, then the terminal values
        Nurbs read_spline(const EntityView &e)
        {
            const auto ndim = e.at(3).as_int();
            if (ndim != 2 && ndim != 3)
                fail(e, "invalid number of dimensions " + std::to_string(ndim));
            const auto n = count(e, 4, 1, "number of segments");
            own_[e.de().de] = 4 + (n + 1) + 12 * n + 12;
            std::vector<Real> t(n + 1);
            for (std::size_t i = 0; i <= n; ++i)
                t[i] = e.at(5 + i).as_real();
            std::vector<detail::HPole> poles;
            std::vector<Real> k(4, t[0]);
            for (std::size_t i = 0; i < n; ++i)
            {
                const Real h = t[i + 1] - t[i];
                if (!(h > 0.))
                    fail(e, "breakpoints not increasing");
                // power basis in s = u - t_i, Bezier in tau = s / h: a, b h, c h^2, d h^3
                std::array<Point<3>, 4> bz{};
                for (std::size_t d = 0; d < 3; ++d)
                {
                    const std::size_t base = 5 + (n + 1) + 12 * i + 4 * d;
                    const Real a = e.at(base).as_real(), b = e.at(base + 1).as_real() * h, c = e.at(base + 2).as_real() * h * h,
                               dd = e.at(base + 3).as_real() * h * h * h;
                    bz[0][d] = a;
                    bz[1][d] = a + b / 3.;
                    bz[2][d] = a + 2. * b / 3. + c / 3.;
                    bz[3][d] = a + b + c + dd;
                }
                if (i > 0) // the first pole of a piece is the last of the previous one: C0 at the breakpoint
                {
                    const Point<3> prev{poles.back()[0], poles.back()[1], poles.back()[2]};
                    const Real gap = distance(prev, bz[0]), size = std::max<Real>(1., norm(prev));
                    if (gap > std::max(resolution_, connection_eps * size))
                        fail(e, "pieces not connected at breakpoint " + std::to_string(t[i]) + " (gap " + std::to_string(gap) + ")");
                    if (gap > connection_note_eps * size)
                        note(e, "pieces connected within the rounding of their coefficients (gaps up to 1e-6 relative), "
                                "the end of each piece kept");
                }
                for (std::size_t j = i == 0 ? 0 : 1; j < 4; ++j)
                    poles.push_back({bz[j][0], bz[j][1], bz[j][2], 1.});
                k.insert(k.end(), i + 1 == n ? 4 : 3, t[i + 1]);
            }
            return Nurbs{poles, k, 3};
        }

        /// Knot vector of `n` values from parameter `first` for the degree p: non decreasing, each knot of
        /// multiplicity at most p + 1, a domain [k[p], k[n - p - 1]] not null. A knot of multiplicity p + 1
        /// inside the domain is a break: the curve is in two pieces there, which may not meet. Knots within
        /// knot_eps of each other are returned equal (the first of them).
        std::vector<Real> knots(const EntityView &e, std::size_t first, std::size_t n, std::size_t p)
        {
            std::vector<Real> k(n);
            for (std::size_t i = 0; i < n; ++i)
                k[i] = e.at(first + i).as_real();
            if (!std::ranges::is_sorted(k))
                fail(e, "knots not in increasing order");
            for (std::size_t i = 0; i < n;)
            {
                // knots within knot_eps are one knot for gbs (unflat_knots, bezier_segments, unify_knots):
                // counted and written as one here, so that the reader and gbs see the same multiplicities
                std::size_t j = i + 1;
                while (j < n && k[j] - k[i] <= knot_eps<Real>)
                    k[j++] = k[i];
                if (j - i > p + 1)
                    fail(e, "knot " + std::to_string(k[i]) + " of multiplicity " + std::to_string(j - i) + " above degree + 1");
                i = j;
            }
            if (!(k[n - p - 1] > k[p]))
                fail(e, "null knot range");
            return k;
        }

        static void check_degree(const EntityView &e, std::int64_t K, std::int64_t M)
        {
            if (M < 1 || K < M || K > std::int64_t(e.size()))
                fail(e, "invalid upper index " + std::to_string(K) + " or degree " + std::to_string(M));
            if (M > max_degree)
                fail(e, "degree " + std::to_string(M) + " above " + std::to_string(max_degree));
        }

        /// The domain [a, b] of a NURBS restricted to [v0, v1], or nullopt if it lies within. A range [v0, v1]
        /// empty, inverted or that does not meet [a, b] (0, 0 written by some systems) keeps [a, b], with a note.
        std::optional<std::pair<Real, Real>> restriction(const EntityView &e, Real a, Real b, Real v0, Real v1)
        {
            const Real eps = detail::param_eps * std::max({1., std::abs(a), std::abs(b)});
            const Real lo = std::max(a, v0), hi = std::min(b, v1);
            if (!(v1 > v0 + eps) || !(hi > lo + eps))
            {
                note(e, "parameter range [" + std::to_string(v0) + ", " + std::to_string(v1) +
                            "] empty or outside the knots: the whole domain of the knots kept");
                return std::nullopt;
            }
            if (lo <= a + eps && hi >= b - eps)
                return std::nullopt;
            return std::pair{lo, hi};
        }

        // 126: K, M, PROP1..4, knots T(-M..N+1), weights W(0..K), points, V0, V1, normal
        Nurbs read_bspline_curve(const EntityView &e)
        {
            const auto K = e.at(1).as_int(), M = e.at(2).as_int();
            check_degree(e, K, M);
            const auto n = std::size_t(K + 1), p = std::size_t(M), nk = n + p + 1;
            const bool polynomial = e.at(5).as_int() == 1;
            own_[e.de().de] = 6 + nk + 4 * n + 2 + 3;
            auto k = knots(e, 7, nk, p);
            std::vector<std::vector<detail::HPole>> rows(1);
            rows[0].reserve(n);
            for (std::size_t i = 0; i < n; ++i)
            {
                const Real w = polynomial ? 1. : e.at(7 + nk + i).as_real();
                if (!(w > 0.) || !std::isfinite(w))
                    fail(e, "weights must be positive");
                const auto x = xyz(e, 7 + nk + n + 3 * i);
                rows[0].push_back({x[0] * w, x[1] * w, x[2] * w, w});
            }
            if (!io::clamped(k, p))
                io::clamp(k, rows, p);
            Nurbs c{rows[0], k, p};
            const Real v0 = e.at(7 + nk + 4 * n).as_real(), v1 = e.at(8 + nk + 4 * n).as_real();
            if (const auto r = restriction(e, k.front(), k.back(), v0, v1))
                c.trim(r->first, r->second);
            return c;
        }

        // 128: K1, K2, M1, M2, PROP1..5, knots S, knots T, weights, points (u fastest), U0, U1, V0, V1
        NurbsSurface read_bspline_surface(const EntityView &e)
        {
            const auto K1 = e.at(1).as_int(), K2 = e.at(2).as_int(), M1 = e.at(3).as_int(), M2 = e.at(4).as_int();
            check_degree(e, K1, M1);
            check_degree(e, K2, M2);
            const auto nu = std::size_t(K1 + 1), nv = std::size_t(K2 + 1), pu = std::size_t(M1), pv = std::size_t(M2);
            if (nu * nv > e.size())
                fail(e, "more poles than parameters");
            const auto nku = nu + pu + 1, nkv = nv + pv + 1, np = nu * nv;
            const bool polynomial = e.at(7).as_int() == 1;
            own_[e.de().de] = 9 + nku + nkv + 4 * np + 4;
            auto ku = knots(e, 10, nku, pu);
            auto kv = knots(e, 10 + nku, nkv, pv);
            const std::size_t w0 = 10 + nku + nkv, x0 = w0 + np;
            // rows along u (one per v), homogeneous poles
            std::vector<std::vector<detail::HPole>> rows(nv, std::vector<detail::HPole>(nu));
            for (std::size_t j = 0; j < nv; ++j)
                for (std::size_t i = 0; i < nu; ++i)
                {
                    const auto idx = i + j * nu;
                    const Real w = polynomial ? 1. : e.at(w0 + idx).as_real();
                    if (!(w > 0.) || !std::isfinite(w))
                        fail(e, "weights must be positive");
                    const auto x = xyz(e, x0 + 3 * idx);
                    rows[j][i] = {x[0] * w, x[1] * w, x[2] * w, w};
                }
            if (!io::clamped(ku, pu))
                io::clamp(ku, rows, pu);
            if (!io::clamped(kv, pv))
            {
                std::vector<std::vector<detail::HPole>> cols(rows[0].size(), std::vector<detail::HPole>(rows.size()));
                for (std::size_t j = 0; j < rows.size(); ++j)
                    for (std::size_t i = 0; i < rows[j].size(); ++i)
                        cols[i][j] = rows[j][i];
                io::clamp(kv, cols, pv);
                rows.assign(cols[0].size(), std::vector<detail::HPole>(cols.size()));
                for (std::size_t i = 0; i < cols.size(); ++i)
                    for (std::size_t j = 0; j < cols[i].size(); ++j)
                        rows[j][i] = cols[i][j];
            }
            std::vector<detail::HPole> hp;
            for (const auto &r : rows)
                hp.insert(hp.end(), r.begin(), r.end());
            NurbsSurface s{hp, ku, kv, pu, pv};
            const std::size_t b0 = x0 + 3 * np;
            if (const auto r = restriction(e, ku.front(), ku.back(), e.at(b0).as_real(), e.at(b0 + 1).as_real()))
                s.trimU(r->first, r->second);
            if (const auto r = restriction(e, kv.front(), kv.back(), e.at(b0 + 2).as_real(), e.at(b0 + 3).as_real()))
                s.trimV(r->first, r->second);
            return s;
        }

        // 102: N, then N pointers to the segments, each starting where the previous one ends; the parameter
        // from 0, the sum of the ranges of the segments
        LocalCurve read_composite(const EntityView &e)
        {
            std::optional<Nurbs> joined;
            bool exact = true;
            for (const auto s : composite_segments(e))
            {
                const auto &seg = local_curve(s);
                exact = exact && seg.exact_parameter;
                if (!joined)
                {
                    joined = seg.c;
                    continue;
                }
                const auto a = joined->end(), b = seg.c.begin();
                const Real tol = std::max(resolution_, connection_eps * std::max<Real>(1., norm(b)));
                if (distance(a, b) > tol)
                    fail(e, "segments not connected: the segment " + std::to_string(s) + " starts " + std::to_string(distance(a, b)) +
                                " away from the end of the previous one");
                // join raises both curves to the larger degree q: at most q poles per span of a curve of lower degree
                const auto q = std::max(joined->degree(), seg.c.degree());
                auto estimate = [q](const Nurbs &c) { return c.poles().size() * (c.degree() < q ? q : 1); };
                if (estimate(*joined) + estimate(seg.c) > max_composite_poles)
                    fail(e, "composite curve of more than " + std::to_string(max_composite_poles) + " poles");
                joined = Nurbs{join(*joined, seg.c)};
            }
            // IGES 4.4: the parameter runs from T(0) = 0, each constituent over the length of its own range
            // (join keeps these lengths, and the start of the first constituent)
            if (const auto [a, b] = joined->bounds(); a != 0.)
                joined->changeBounds(0., b - a);
            return {*joined, exact};
        }

        /// The rail of a ruled surface, or the directrix of a tabulated cylinder, on [0, 1].
        Nurbs normalized(std::uint32_t de)
        {
            auto c = local_curve(de).c;
            c.changeBounds(0., 1.);
            return c;
        }

        // 118: DE1, DE2, DIRFLG, DEVFLG; S(u, v) = (1 - v) C1(u) + v C2(u), the curves on [0, 1]
        LocalSurface read_ruled(const EntityView &e)
        {
            own_[e.de().de] = 4;
            const auto d1 = e.at(1).as_pointer(), d2 = e.at(2).as_pointer();
            if (e.form() == 0)
            {
                // equal relative arc length: the same as equal relative parameter for two lines only
                const auto lines = f_.entity(d1).type() == 110 && f_.entity(d2).type() == 110;
                if (!lines)
                    unsupported(e, "ruled surface of form 0 (equal relative arc length) between curves other than lines");
            }
            std::vector<Nurbs> c{normalized(d1), normalized(d2)};
            if (e.at(3).as_int() == 1)
                c[1].reverse();
            // a polynomial rail of constant weight w: weight 1 (the same curve)
            for (auto &ci : c)
                if (detail::equal_weights(ci.poles()) && ci.poles().front()[3] != 1.)
                {
                    auto h = ci.poles();
                    const Real w = h.front()[3];
                    for (auto &x : h)
                        x = {x[0] / w, x[1] / w, x[2] / w, 1.};
                    ci = Nurbs{h, ci.knotsFlats(), ci.degree()};
                }
            unify_curves(c);
            bool exact = local_curve(d1).exact_parameter && local_curve(d2).exact_parameter;
            // (1 - v) C1 + v C2 with C1 = A1 / w1, C2 = A2 / w2: interpolating the homogeneous poles gives the
            // weight (1 - v) w1 + v w2, the right rulings but a wrong v when w1 and w2 differ. Exact: both rails
            // on the denominator w1 w2 (A1 w2 / w1 w2 and A2 w1 / w1 w2), of degree 2p
            const bool same_weights = std::ranges::equal(c[0].poles(), c[1].poles(), [](const detail::HPole &a, const detail::HPole &b) {
                return std::abs(a[3] - b[3]) <= 4. * std::numeric_limits<Real>::epsilon() * std::max(std::abs(a[3]), std::abs(b[3]));
            });
            if (!same_weights)
            {
                auto r0 = detail::times_weight(c[0], c[1]);
                auto r1 = detail::times_weight(c[1], c[0]);
                if (r0 && r1)
                    c = {std::move(*r0), std::move(*r1)};
                else
                {
                    exact = false;
                    note(e, "rails of different weights that could not be given the same knots: v is not the "
                            "parameter of the ruled surface");
                }
            }
            auto poles = c[0].poles();
            poles.insert(poles.end(), c[1].poles().begin(), c[1].poles().end());
            return {NurbsSurface{poles, c[0].knotsFlats(), std::vector<Real>{0., 0., 1., 1.}, c[0].degree(), 1}, exact};
        }

        // 120: L (axis, a 110), C (generatrix), SA, TA; u along the generatrix, v the angle of rotation
        LocalSurface read_revolution(const EntityView &e)
        {
            own_[e.de().de] = 4;
            const auto axis = e.at(1).as_pointer(), gen = e.at(2).as_pointer();
            const Real sa = e.at(3).as_real(), ta = e.at(4).as_real();
            if (f_.entity(axis).type() != 110)
                fail(e, "the axis of revolution is not a line (110)");
            const auto &l = local_curve(axis).c;
            const auto a = l.begin(), b = l.end();
            if (!(ta > sa) || ta - sa > 2. * std::numbers::pi * (1. + full_turn_angle_eps))
                fail(e, "invalid angles of rotation " + std::to_string(sa) + ", " + std::to_string(ta));
            auto s = build_revolution(local_curve(gen).c, ax1<Real, 3>{a, b - a}, sa, std::min(ta, sa + 2. * std::numbers::pi));
            s.invertUV(); // build_revolution: u the angle, v the generatrix
            return {s, false};
        }

        // 122: DE (directrix), LX, LY, LZ (end of the generatrix from the start of the directrix); u, v on [0, 1]
        LocalSurface read_tabulated(const EntityView &e)
        {
            own_[e.de().de] = 4;
            const auto d = e.at(1).as_pointer();
            auto c = normalized(d);
            const auto v = xyz(e, 2) - c.begin();
            if (!(norm(v) > 0.))
                fail(e, "null generatrix");
            return {build_extrusion(c, v, 0., 1.), local_curve(d).exact_parameter};
        }
    };
} // namespace gbs::iges
