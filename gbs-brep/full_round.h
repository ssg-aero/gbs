#pragma once
/**
 * @file full_round.h
 * @brief Full round fillets (stage 8, `docs/sources/design/brep_palier8_face_blends.md`, § 3;
 * PR 3: `docs/sources/design/brep8_pr03_full_round.md`, PR 4: `brep8_pr04_full_round_loops.md`,
 * PR 6: `brep8_pr06_rounded_end.md`, PR 7: `brep8_pr07_full_round_face_sets.md`):
 * the middle face M between two faces F1
 * and F2 replaced by the fillet tangent to the three, whose radius follows the geometry (the
 * "Tritangent Fillet" of CATIA, the "Full round fillet" of SolidWorks): the top of a rib rounded
 * into a half cylinder, the blunt trailing edge of a blade rounded, the rim of a disc rounded
 * round a loop.
 *
 * **Geometry.** A ball touching the three faces rolls along M:
 * 1. its **stations** are on the **guide**, the edge between M and F1: in the plane normal to the
 *    guide at its parameter t, the centre c, the radius r and the three contacts are the solution
 *    of c = S_k(u_k, v_k) -+ r N_k(u_k, v_k) for the three faces and (c - g(t)) . g'(t) = 0
 *    (Gauss-Newton on 10 unknowns, from the station next to it; the first from the circle
 *    inscribed in the tangents of the faces in that plane). There is no virtual edge: between
 *    parallel flanks F1 and F2 never meet. The march (PR 4) is that of `fillet_law`: 512 steps
 *    over the guide from its middle, each halved where Gauss-Newton fails or the ball jumps to
 *    another root (a contact moved further than 4 times what the guide carries it by, its move
 *    and its turn times the distance of the contact, measured on the step halved: past a thin
 *    nose the plane of the station meets M again); faces closing across a seam without being
 *    periodic seen past it (`SeamlessSurface`). A station failing from the one before (not a
 *    jump) starts again from the circle inscribed in the tangents of the faces, as in PR 3 (the
 *    speed of the parameter of a side jumping). Round a loop it starts where the contact of a
 *    closed B-spline side crosses its seam (question 14);
 * 2. the **section** is the arc of the characteristic circle of the ball, the circle through its
 *    three contacts (the ball of a varying radius touches its envelope along that circle, not
 *    along a great circle), from the contact on F1 to the contact on F2 by the contact on M: a
 *    half turn between parallel flanks, more where they come nearer away from M (`arc_through`);
 * 3. the **surface** is read on the stations (PR 4, § 3.7 of the stage), whatever the faces:
 *    the centres on a line and the radius constant, a cylinder; on a line and the radius linear
 *    along it, a cone (its apex where the radius vanishes); on a circle and the radius constant,
 *    a torus. Kept only if, at the stations and between them, the exact arcs lie on it within
 *    `approx_tol` / 2 and its normal within `angular_tol` / 2, the contacts on it within tol;
 *    the pcurves of the contacts interpolated through the stations (in pieces between the knots
 *    of the guide below C3, or where a guide on a surface crosses its knots), the centre line
 *    too. Otherwise the rational B-spline skinned through the sections (`skinned`), within
 *    `approx_tol` of them and its normal within `angular_tol`, creased (one-sided derivatives)
 *    at the knots below C2 of the guide, of a surface it runs on and of the faces of the contacts
 *    (a guide G1 only: a line then an arc). The fillet is continued past the
 *    ends of the guide by `extension` times the radius, and by as far as the other edge of M
 *    runs past them (an oblique end).
 * The ball is on the side of the material where M is convex along both its edges with the sides
 * (the fillet takes material off), outside where it is concave along both (the bottom of a slot:
 * the fillet adds material).
 *
 * **Folding** (PR 4, question 18), which `check` does not see, refused at the contacts of 129
 * stations: the larger principal curvature of a face toward the ball over that of the ball, (a)
 * across, nearer the arc of the section (the arc would leave the face: a precaution, the ball
 * vanishing first), (b) along, nearer the guide (the centre line would fold back); (b) along the
 * edges too where the march stops (no ball where a face folds).
 *
 * **Topology.** On a copy of the solid, M is taken out and collapsed onto the guide: the edge
 * between M and F2 replaced by the guide in F2 (its pcurve there the old one of that edge,
 * reparametrized on the guide: `guide_on_other`), the edges of M with its end faces reduced to
 * their vertex. M round a loop (PR 4, § 3.5): its two edges with the sides closed, M a ring of
 * two wires or closed by seams; no end face, the blend of a closed edge. The copy has the topology of the solid with a sharp edge in place of M (not its
 * geometry: F2 is a width of M away from that edge), which is what the blends of `blend.h` need:
 * F1 and F2 cut along the contacts, each end face cutting the fillet where it meets it (a free
 * end, `free_end`), the result checked (`check`). The collapsed copy is erased.
 *
 * **Rounded ends** (PR 6): an end face E tangent to both sides where they meet it (the half
 * cylinder at the end of a stadium rib, a half cone of the same draft, the end of a keyway: one
 * face, met by M along one edge or several). The last ball is that of the station t* where the
 * contact on F1 crosses the edge between E and F1; centred on the axis of E, it touches E along
 * the circle through its contacts on the sides. Checked whatever the surface of E (a B-spline of
 * revolution passes): the contact on F2 at t* on its edge with E (coaxial), the circle on E within
 * tol and tangent to it within `angular_tol` at 9 points, inside E (`cap_of`). The fillet ends on
 * its section at t* (a great circle where the radius is constant, a small one where it varies: a
 * tapered rib with a rounded tip), the face of the sphere of the ball between that section and the
 * circle closes it (`EdgeBlend::caps`, `BlendCap`; a cap end, `blend_detail::cap_end`), E is cut
 * along the circle (the part above goes with M) and its edges with the sides where the contacts end.
 *
 * **Ends in several faces** (PR 7c). A rounded end drawn in several faces (a half cylinder in two
 * quarters, a half cone in strips: `round_run`) is one rounded end: the circle of the last ball is
 * cut where it crosses the edges between its faces, checked on each, one sphere closes it
 * (`BlendCap::pieces`). Another end in several faces, none tangent to a side (a flat end cut in
 * faces, a chamfered end, a prow), cuts the fillet by each in turn (`blend_detail::free_end_ring`),
 * the fillet continued as far as the end goes; the edge between two faces that touches the ball
 * where it starts, on M (an end symmetric about the middle), is kept whole. The faces of the end are
 * kept as they are.
 *
 * **One face on both sides** (F1 = F2: a blade of one patch lofted from open sections, a U swept
 * from one curve): the face meets M along two edges, the guide the first. On the copy it is split
 * along the isoparametric line halfway between them (`split_between`: both edges isoparametric
 * in one direction), from where that line crosses the contour of the face to where it crosses it
 * again (an end cut obliquely, the root of a blade fused to its hub), a piece on each side; the
 * pieces are merged again on the result and the edges the cut split joined back at its ends
 * (`merge_pieces`): the result has the faces and the edges of the solid given. Refused: a face
 * closing on itself across a seam, a line crossing the contour other than twice.
 *
 * **Sets of faces** (PR 7): each side and the middle may be faces joined tangentially (a flank
 * of planes and cylinders, a top in patches, a blade in patches). The guide is then a chain of
 * edges, M with F1, open. Each set must hold its whole tangent chain along the middle
 * (`missing_faces`: otherwise refused, naming the faces to add to each set). The chain is cut in
 * **pieces** (`pieces_of`), each with one face of each set holding its contacts: first the edges
 * of the guide, then each piece marched (the march of one face, on the supports of its faces
 * continued) and cut where a contact leaves its face, across an edge of its set, the part beyond
 * with the face there; again until nothing changes. Each piece is the full round of its three
 * faces over its range of the guide (`Range`). On a copy, the guide is split where the pieces
 * meet, each face of a side gets the pieces of the guide whose contact it holds (a piece of the
 * guide passing to the next face of F1 where the contact does, the edges of M with F2 replaced
 * as `collapse` does), each edge between two faces of a side is put, at its end on the middle, on
 * the vertex where the contacts pass from one to the other, and the faces of M are taken out
 * (`reduce`): the breaks of the three sets need not fall at the same places along the guide. The
 * blends of the pieces, a chain of tangent edges, join at their vertices; the fillets of pieces
 * next to each other on one primitive are merged (`merge_primitives`). Free ends and rounded ends
 * at the ends of the chain as for one face. Refused, not handled yet: the same face on both sides
 * with sets.
 *
 * Refused (`InvalidId`): a face dead or not of the solid, a face both a side and the middle, a
 * middle face that has no edge with a side (or not two with a face on both sides), the faces of a
 * side not joined tangentially. Refused (`InvalidBounds`): a section other than the arc of circle,
 * setbacks, tolerances not positive. Refused (`NonGeneric`): a set stopping inside a tangent chain
 * (the faces to add named), a middle whose faces are not joined tangentially (a ridge), a middle face with holes, meeting a
 * side along several edges, narrowing to a point, with several faces at an end, some tangent to a
 * side, that are not one rounded end (a flat end with its edges rounded), or ending on a face tangent to one side only,
 * all not handled; a rounded end not coaxial with the last ball, that it does not touch along a
 * circle, or whose circle leaves it (each advising to fillet the edges of M instead); a loop
 * that does not close, an edge of M closed and the other not, a guide that kinks (its tangent
 * turning at a knot), two closed sides whose contacts
 * cross their seams at different stations (the loop has one vertex); folding (a) or (b);
 * one face on both sides whose edges with M are not isoparametric in one direction (split it);
 * a middle face convex along a side and concave along the other; no ball touching the three
 * faces; a contact out of its face; balls that nest (the middle face narrows faster than the ball
 * moves along it); an end face that does not cut the fillet, or a middle face too narrow at its
 * end for the fillet to meet it. On failure the model is left as it was.
 *
 * Sources: Vida, Martin and Várady, "A survey of blending methods that use parametric surfaces"
 * (Computer-Aided Design 26(5), 1994), § 5 (blends of three surfaces); the envelope of a family
 * of spheres (canal surfaces) for the characteristic circle; the behaviour of CATIA and of
 * SolidWorks.
 */
#include <gbs-brep/face_blend.h>
#include <gbs-brep/split.h>
#include <gbs-brep/unify.h>
#include <gbs/bsstools.h>

#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cmath>
#include <format>
#include <functional>
#include <map>
#include <memory>
#include <numbers>
#include <optional>
#include <set>
#include <span>
#include <tuple>
#include <typeinfo>
#include <limits>
#include <string>
#include <vector>

namespace gbs::brep
{
    namespace full_round_detail
    {
        /// The three faces of a full round and the edges of the middle one.
        template <std::floating_point T>
        struct Setup
        {
            std::array<FaceId, 3> f;                    ///< F1, M, F2
            std::array<EdgeId, 2> guide;                ///< M with F1 (the guide), M with F2
            std::array<fillet_detail::Side<T>, 3> side; ///< F1 and M along the guide, F2 along the other edge
            bool convex{};                              ///< M convex along both edges: the ball in the material
            std::array<std::vector<EdgeId>, 2> ends;    ///< the edges of M at the end v1 of the guide, at its end v2
            bool same{};                                ///< the other edge runs as the guide (its v1 at the end v1 of the guide)
            bool one{};                                 ///< one face on both sides (F1 = F2: a blade of one patch)
            bool closed{};                              ///< M round a loop (the rim of a disc): its edges with the sides closed, no end face
            /// a rounded end at the end v1 of the guide, at its end v2 (PR 6): the end face there
            /// tangent to both sides, the full round closed by the sphere of its last ball
            std::array<bool, 2> cap{};
            std::array<FaceId, 2> end_face;             ///< the end face at each end (none: a loop), the first from the guide of several
            std::array<std::vector<FaceId>, 2> end_faces; ///< the faces at each end in turn, from the guide to the other edge of M (PR 7c; none: a loop)
            /// an end face nearly tangent to both sides, beyond `angular_tol` (`nearly_tangent`):
            /// the larger sine, named if its free end is refused; zero otherwise
            std::array<T, 2> near{};
        };

        /// The ball of a station: its centre, its radius, its contacts on F1, M and F2 and their parameters.
        template <std::floating_point T>
        struct Ball
        {
            point<T, 3> c;
            T r{};
            std::array<point<T, 3>, 3> p;
            std::array<point<T, 2>, 3> uv;
        };

        /**
         * How far from tangent the faces g and h, which meet at p, are there: the sine of the angle
         * between their outward normals at the feet of p (within 10 tol of it on both), the same
         * way; none where p is off a face or the normals point apart.
         */
        template <std::floating_point T>
        auto tangency(const Model<T> &m, const blend_detail::SolidView<T> &sv, FaceId g, FaceId h, const point<T, 3> &p, T tol) -> std::optional<T>
        {
            std::array<point<T, 3>, 2> n;
            for (std::size_t k = 0; k < 2; ++k)
            {
                const FaceId f = k == 0 ? g : h;
                const auto &srf = *m.face(f).surface;
                const auto y = extrema_surf_pnt(srf, p, tol / T(100), std::array<std::size_t, 2>{10, 10});
                if (!(y[2] <= T(10) * tol))
                    return std::nullopt;
                try
                {
                    n[k] = sv.outward(f, srf, point<T, 2>{y[0], y[1]});
                }
                catch (const std::exception &)
                {
                    return std::nullopt;
                }
            }
            if (!(n[0] * n[1] > T(0)))
                return std::nullopt;
            return norm(cross(n[0], n[1]));
        }

        /**
         * Whether the faces g and h, which meet at p, are tangent there: `tangency` within
         * `angular_tol` (the tolerance of the contacts of the full round: a rounded end imported as
         * a B-spline fitted to its half cylinder turns from the side by a few 1e-6, code review of
         * PR 6).
         */
        template <std::floating_point T>
        bool tangent_at(const Model<T> &m, const blend_detail::SolidView<T> &sv, FaceId g, FaceId h, const point<T, 3> &p, T tol, T angular_tol)
        {
            const auto x = tangency(m, sv, g, h, p, tol);
            return x && *x <= angular_tol;
        }

        /**
         * How far a rounded end may be drawn loosely, beyond `angular_tol` and `tol`: the sine of
         * the angle of the end face with the sides (about 3 degrees), and the gap of the end face
         * from the circle of the last ball over its radius (the same fraction: an end face drawn as
         * a circle off the axis of the ball by eps is about eps r / r = sin off tangent, and eps off
         * that circle). Within it an end face is "nearly tangent": the refusal of its free end
         * (ill posed: the contacts meet the face at a grazing angle) names it and gives the
         * angular_tol and tol that make it a rounded end; a rounded end refused for its gap or its
         * turn advises raising them. Beyond it, the end face is not a rounded end drawn loosely but
         * another shape (a half ellipse, a skewed end), tolerances of a few percent of the radius
         * would only hide it: the refusal says that a rounded end does not apply (usage report of
         * the guide, PR 6). A free end that builds is never affected.
         */
        template <std::floating_point T>
        inline constexpr T nearly_tangent = T(0.05);

        /**
         * Whether the options oe give the same geometry as o: every option the geometry of a full
         * round reads (a new one read there goes here too, code review of PR 5 and PR 7).
         */
        template <std::floating_point T>
        bool same_geometry_options(const FilletOptions<T> &oe, const FilletOptions<T> &o)
        {
            const auto &ia = oe.intersect, &ib = o.intersect;
            return oe.tol == o.tol && oe.approx_tol == o.approx_tol && oe.angular_tol == o.angular_tol && oe.extension == o.extension && ia.tol == ib.tol &&
                   ia.angular_tol == ib.angular_tol && ia.max_pairs == ib.max_pairs && ia.closed_forms == ib.closed_forms && ia.max_turn == ib.max_turn;
        }

        /// What a refusal of a full round on sets of faces that is not handled says to do instead (PR 7).
        /// (the edges joined tangentially to those of the middle with the sides go with them: a
        /// chain of tangent edges is filleted whole, finishing pass of PR 7c)
        inline constexpr const char *fillet_edges_instead = "fillet the edges of the middle with the sides instead, with every edge joined tangentially to them "
                                                            "(a chain of tangent edges is filleted whole: all the edges of the middle face where they "
                                                            "join smoothly), at a radius under half its width";

        /// What a nearly tangent end face would need to be a rounded end (`cap_of` measuring only): the largest gap and turn, the radius of the ball.
        template <std::floating_point T>
        struct CapMeasure
        {
            T gap{}, turn{}, radius{};
        };

        /**
         * The outward normal of the face f at the point of its edge e at t, by the pcurve of e on f
         * (not by a projection: on a face some tol to a thousand tol wide it may stop short of the
         * foot); none where the edge has no pcurve there.
         */
        template <std::floating_point T>
        auto normal_on(const Model<T> &m, const blend_detail::SolidView<T> &sv, FaceId f, EdgeId e, T t) -> std::optional<point<T, 3>>
        {
            try
            {
                const auto pc = sv.pcurve(f, e);
                if (!pc)
                    return std::nullopt;
                return sv.outward(f, *m.face(f).surface, pc->value(t));
            }
            catch (const std::exception &)
            {
                return std::nullopt;
            }
        }

        /// The same at the vertex v of e.
        template <std::floating_point T>
        auto normal_on(const Model<T> &m, const blend_detail::SolidView<T> &sv, FaceId f, EdgeId e, VertexId v) -> std::optional<point<T, 3>>
        {
            return normal_on(m, sv, f, e, m.edge(e).v1 == v ? m.edge(e).u1 : m.edge(e).u2);
        }

        /// Whether two normals are one within `angular_tol` (as `tangent_at`); false where one is missing.
        template <std::floating_point T>
        bool same_normal(const std::optional<point<T, 3>> &a, const std::optional<point<T, 3>> &b, T angular_tol)
        {
            return a && b && *a * *b > T(0) && norm(cross(*a, *b)) <= angular_tol;
        }

        /// An edge of the middle and the face next to it there, out of the middle.
        struct RimEdge
        {
            EdgeId edge;
            FaceId face;
            VertexId v1, v2; ///< in turn along the rim
        };

        /**
         * Whether the faces along the run of edges of the middle (in turn) are one rounded end
         * drawn in several faces (PR 7c of stage 8: a half cylinder in two quarters, in strips,
         * a half cone): each joined tangentially to the next (within `angular_tol`), their normals
         * at the edges of the middle toward one axis, through the middle of the ends of the run,
         * within `nearly_tangent` (a cylinder or a cone, whatever the slope of the middle; not a
         * flat end with its edges rounded, nor the sides with their end). That the last ball
         * touches each face along one circle is checked by `cap_of`.
         */
        template <std::floating_point T>
        bool round_run(const Model<T> &m, const blend_detail::SolidView<T> &sv, std::span<const RimEdge> run, T tol, T angular_tol)
        {
            using fillet_detail::unit;
            std::set<FaceId> seen{run.front().face};
            for (std::size_t i = 0; i + 1 < run.size(); ++i)
            {
                const FaceId a = run[i].face, b = run[i + 1].face;
                if (a == b)
                    continue;
                if (!seen.insert(b).second || !same_normal(normal_on(m, sv, a, run[i].edge, run[i].v2), normal_on(m, sv, b, run[i + 1].edge, run[i].v2), angular_tol))
                    return false;
            }
            const auto A = m.vertex(run.front().v1).pnt, B = m.vertex(run.back().v2).pnt;
            const point<T, 3> c = (A + B) / T(2);
            const T r = norm(A - B) / T(2);
            const auto na = normal_on(m, sv, run.front().face, run.front().edge, run.front().v1), nb = normal_on(m, sv, run.back().face, run.back().edge, run.back().v2);
            if (!na || !nb || !(r > tol))
                return false;
            std::vector<std::array<point<T, 3>, 2>> at;
            for (const auto &x : run)
            {
                const auto &e = m.edge(x.edge);
                for (const T s : {T(0.25), T(0.5), T(0.75)})
                {
                    const T t = e.u1 + s * (e.u2 - e.u1);
                    const auto p = e.curve->value(t);
                    const auto n = normal_on(m, sv, x.face, x.edge, t);
                    if (!n)
                        return false;
                    at.push_back({p, *n});
                }
            }
            // the axis: across the differences of the normals (they make one angle with it)
            point<T, 3> axis{};
            for (const auto &[p, n] : at)
                if (const auto x = cross(*nb - *na, n - *na); norm(x) > norm(axis))
                    axis = x;
            if (!(norm(axis) > T(0.5)))
                return false;
            axis = unit(axis);
            return std::ranges::all_of(at, [&](const auto &x) {
                const auto b = cross(x[1], axis);
                return norm(b) > T(0) && std::abs((x[0] - c) * unit(b)) <= nearly_tangent<T> * r;
            });
        }

        /**
         * The faces at the ends of the middle face of the setup q (its runs `q.ends` known): an end
         * face each, whether it is a rounded end (`cap`) or nearly one (`near`); refused where an
         * end is a point, several faces tangent to a side that are not one rounded end, or a face tangent to one side only (file header). `mid`:
         * the other faces of the middle (a chain of guides, PR 7), not end faces; `only`: one end
         * (0 or 1), both otherwise.
         */
        template <std::floating_point T>
        void end_faces(const Model<T> &m, const blend_detail::SolidView<T> &sv, Setup<T> &q, const std::set<FaceId> &mid, const FilletOptions<T> &o,
                       const std::string &op, std::size_t only = 2)
        {
            // the faces at each end of M, and whether one is tangent to a side where it meets it
            // there (`tangent_at`): at the vertex of the edge of M with it on that side
            auto tangent_to = [&](FaceId end, EdgeId e, std::size_t side) {
                // (the vertex of e on the edge of M with that side, F2 along the other edge)
                const auto &ge = m.edge(q.guide[side == 0 ? 0 : 1]);
                for (const VertexId v : {m.edge(e).v1, m.edge(e).v2})
                    if (v == ge.v1 || v == ge.v2)
                        return tangency(m, sv, end, q.f[side == 0 ? 0 : 2], m.vertex(v).pnt, o.tol);
                return std::optional<T>{};
            };
            auto end_of = [&](EdgeId e) {
                const auto us = sv.users(e);
                if (us.size() != 2)
                    return FaceId{};
                const bool m0 = us[0] == q.f[1] || mid.contains(us[0]), m1 = us[1] == q.f[1] || mid.contains(us[1]);
                return m0 && !m1 ? us[1] : m1 && !m0 ? us[0] : FaceId{};
            };
            for (std::size_t kr = 0; kr < 2; ++kr)
            {
                if (only < 2 && kr != only)
                    continue;
                const auto &run = q.ends[kr];
                if (std::ranges::all_of(run, [&](EdgeId e) { return m.edge(e).degenerate; }))
                    blend_detail::refuse<T>(op, "a middle face narrowing to a point (its sides meet at an end of it: not handled; fillet_faces takes such a face)",
                                            {q.f[1]});
                // (one end face met along several edges: an arc of the top split by a vertex, a
                // rounded end unified from two faces; one end all the same)
                const bool one_face = std::ranges::all_of(run, [&](EdgeId e) { return end_of(e).valid() && end_of(e) == end_of(run.front()); });
                // the faces in turn from the guide, as the vertices of its run
                std::vector<RimEdge> rim;
                {
                    std::vector<EdgeId> left(run.begin(), run.end());
                    const auto &ge = m.edge(q.guide[0]);
                    VertexId v = kr == 0 ? ge.v1 : ge.v2;
                    while (!left.empty())
                    {
                        const auto it = std::ranges::find_if(left, [&](EdgeId e) { return m.edge(e).v1 == v || m.edge(e).v2 == v; });
                        if (it == left.end())
                            break;
                        const VertexId w = m.edge(*it).v1 == v ? m.edge(*it).v2 : m.edge(*it).v1;
                        rim.push_back(RimEdge{*it, end_of(*it), v, w});
                        v = w;
                        left.erase(it);
                    }
                    q.end_faces[kr].clear();
                    for (const auto &x : rim)
                        if (x.face.valid() && (q.end_faces[kr].empty() || q.end_faces[kr].back() != x.face))
                            q.end_faces[kr].push_back(x.face);
                }
                const bool in_turn = rim.size() == run.size() && std::ranges::all_of(rim, [](const RimEdge &x) { return x.face.valid(); });
                // (a rounded end in several faces, PR 7c: the faces at its ends tangent to the sides, one round)
                q.cap[kr] = !one_face && in_turn &&
                            same_normal(normal_on(m, sv, rim.front().face, rim.front().edge, rim.front().v1), normal_on(m, sv, q.f[0], q.guide[0], rim.front().v1), o.angular_tol) &&
                            same_normal(normal_on(m, sv, rim.back().face, rim.back().edge, rim.back().v2), normal_on(m, sv, q.f[2], q.guide[1], rim.back().v2), o.angular_tol) &&
                            round_run(m, sv, std::span<const RimEdge>{rim}, o.tol, o.angular_tol);
                if (run.size() != 1 && !one_face && !q.cap[kr])
                {
                    // a rounded end in several faces (a half cylinder in two quarters, an import):
                    // the first face of the run tangent to a side, or the last to the other
                    std::vector<ShapeId> faces{q.f[1]};
                    bool rounded = false;
                    for (auto e : run)
                        if (const FaceId f = end_of(e); f.valid())
                        {
                            faces.push_back(f);
                            for (const VertexId v : {m.edge(e).v1, m.edge(e).v2})
                                for (const FaceId side : {q.f[0], q.f[2]})
                                    rounded = rounded || tangent_at(m, sv, f, side, m.vertex(v).pnt, o.tol, o.angular_tol);
                        }
                    // (unify_faces tried on a copy: the faces of the end all merged, a rounded
                    // end in pieces; some left, not one end: faces of the sides not given, the sets
                    // stopping before a rounded end; code review of PR 7b)
                    if (rounded)
                    {
                        detail::stop_point(o.stop, op);
                        Model<T> trial = m;
                        auto uses = trial.shell(sv.shells.front()).faces;
                        // (merged into one face among themselves, a new one or one of them kept:
                        // the faces each piece ends in, read from the history of the merges, all
                        // one, and no other face merged into it; the pieces of a side given in
                        // part merged with the faces given are not a rounded end in pieces, second
                        // code review of PR 7b)
                        const auto rep = unify_faces(trial, uses, o.tol).history;
                        std::map<FaceId, FaceId> into;
                        for (const auto &[made, a, b] : rep)
                            for (const FaceId x : {a, b})
                                if (x.valid())
                                    into[x] = made;
                        auto last = [&](FaceId x) {
                            while (into.contains(x))
                                x = into.at(x);
                            return x;
                        };
                        std::set<FaceId> ends, others;
                        for (const auto &x : faces)
                            if (std::get<FaceId>(x) != q.f[1])
                                ends.insert(last(std::get<FaceId>(x)));
                        for (const auto &[x, y] : into)
                            if (!std::ranges::contains(faces, ShapeId{x}))
                                others.insert(last(x));
                        const bool all = ends.size() == 1 && !others.contains(*ends.begin());
                        if (all)
                            blend_detail::refuse<T>(op,
                                                    std::string("several faces at an end of the middle face, tangent to a side, that lie on one surface but are not "
                                                                "one rounded end (tangent to one side only, or off tangent to the other): ") +
                                                        fillet_edges_instead,
                                                    std::move(faces));
                        // (what the merges say of the end, each said only where it holds: a face
                        // at the end merged with a side, a side given in part up to the end or a
                        // piece of the end on a side; faces of the end merged among themselves, a
                        // rounded end in several faces; neither, faces on different surfaces that
                        // merging does not help: a flat end with its edges rounded, third code
                        // review of PR 7b)
                        const FaceId s0 = last(q.f[0]), s2 = last(q.f[2]);
                        std::map<FaceId, int> into_end;
                        bool onto_side = false;
                        for (const auto &x : faces)
                            if (const FaceId y = std::get<FaceId>(x); y != q.f[1])
                            {
                                const FaceId l = last(y);
                                if (l == s0 || l == s2)
                                    onto_side = true;
                                else
                                    ++into_end[l];
                            }
                        const bool in_pieces = std::ranges::any_of(into_end, [](const auto &c) { return c.second > 1; });
                        std::string what;
                        if (onto_side)
                            what = "a face at the end lying on the surface of a side: a side given in part up to the end, or a piece of the end on a side";
                        if (in_pieces)
                            what += std::string(what.empty() ? "" : "; ") + "a rounded end in several faces";
                        if (!onto_side && !in_pieces)
                            blend_detail::refuse<T>(op,
                                                    std::format("several faces at an end of the middle face, tangent to a side, that are not one rounded end "
                                                                "({} faces on different surfaces, that unify_faces does not merge: a flat end with its "
                                                                "edges rounded, say): {}, and under the radii of curvature of the faces of the end",
                                                                faces.size() - 1, fillet_edges_instead),
                                                    std::move(faces));
                        blend_detail::refuse<T>(op,
                                                std::format("several faces at an end of the middle face, tangent to a side, that are not one rounded end "
                                                            "({} faces: {}): merge the faces of the end first where they lie on one surface (unify_faces), "
                                                            "then complete the sets (full_round_sets; new faces: find them on the solid); otherwise {}",
                                                            faces.size() - 1, what, fillet_edges_instead),
                                                std::move(faces));
                    }
                    // (not a rounded end: a flat end cut in faces, a chamfered end, a prow: a free
                    // end cut by each in turn, `free_end_ring`, PR 7c; in the way of an end whose
                    // edges with the middle do not follow on)
                    if (!in_turn)
                        blend_detail::refuse<T>(op,
                                                std::format("several faces at an end of the middle face ({} faces, not a rounded end: not handled): {}", faces.size() - 1,
                                                            fillet_edges_instead),
                                                std::move(faces));
                }
            }
            // an end face tangent to both sides where they meet it at the end of M: a rounded end
            // (the half cylinder at the end of a rib, PR 6: the full round closed by the sphere of
            // its last ball); tangent to one only, refused
            for (std::size_t k = 0; k < 2; ++k)
            {
                if (only < 2 && k != only)
                    continue;
                const FaceId end = end_of(q.ends[k].front());
                q.end_face[k] = end;
                if (!end.valid())
                    continue;
                if (q.end_faces[k].size() > 1)
                {
                    q.end_face[k] = q.end_faces[k].front();
                    continue;
                }
                // (the sine on each side: the smallest over the edges of the end)
                std::array<T, 2> sine{T(1), T(1)};
                for (auto e : q.ends[k])
                    for (std::size_t d = 0; d < 2; ++d)
                        if (const auto x = tangent_to(end, e, 2 * d))
                            sine[d] = std::min(sine[d], *x);
                const bool t1 = sine[0] <= o.angular_tol, t2 = sine[1] <= o.angular_tol;
                // nearly tangent to both, not within angular_tol: a free end, named in its refusal
                // (`nearly_tangent`)
                if (!t1 && !t2 && sine[0] <= nearly_tangent<T> && sine[1] <= nearly_tangent<T>)
                    q.near[k] = std::max(sine[0], sine[1]);
                if (t1 != t2)
                    blend_detail::refuse<T>(op,
                                            "an end face tangent to one side only (rounded on one side, sharp on the other: not handled); fillet the "
                                            "edges of the middle face instead, at a radius under half its width",
                                            {q.f[1], end, t1 ? q.f[0] : q.f[2]});
                q.cap[k] = t1 && t2;
            }
        }

        // ---- sets of faces (PR 7 of stage 8, `brep8_pr07_full_round_face_sets.md`): a chain of guides

        /// A face written in a message, as Python prints it.
        inline auto named(FaceId f) -> std::string { return std::format("FaceId({})", f.index); }

        /**
         * Whether the face h along the middle (the faces mid) is a rounded end across it: its
         * edges with the middle one run from A to B, h tangent at A and at B to a neighbour there
         * (`tangent_at`, as `end_faces` reads a rounded end), the middle between A and B (the
         * midpoint of AB brought onto a face of the middle is not out of it), and its outward
         * normals at A and B opposite (within `nearly_tangent`) once their component along the
         * normal of the middle there is taken off: the end of a rib or of a wall, upright (a half
         * cylinder) or drafted (a half cone, its normals 180 - 2 a degrees apart), the leading
         * edge of a blade. Not a half of the side of a ring (the hole between A and B), a bend of
         * a side (normals not opposite across the middle), nor a rounded end in pieces (each turns
         * by less).
         * The sides of a full round stop there (`missing_faces`: their tangent chains went round it
         * to the other side, second code review of PR 7b).
         */
        template <std::floating_point T>
        bool rounded_end_across(const Model<T> &m, const blend_detail::SolidView<T> &sv, FaceId h, const std::set<FaceId> &mid, T tol, T angular_tol)
        {
            std::map<VertexId, int> count;
            for (auto w : m.face(h).wires)
                for (const auto &ce : m.wire(w).coedges)
                    if (const auto &e = m.edge(ce.edge); !e.degenerate && std::ranges::any_of(sv.users(ce.edge), [&](FaceId x) { return mid.contains(x); }))
                        ++count[e.v1], ++count[e.v2];
            std::vector<VertexId> ends;
            for (const auto &[v, n] : count)
                if (n == 1)
                    ends.push_back(v);
            if (ends.size() != 2)
                return false;
            const auto &srf = *m.face(h).surface;
            auto normal = [&](const point<T, 3> &p) -> std::optional<point<T, 3>> {
                try
                {
                    const auto y = extrema_surf_pnt(srf, p, tol / T(100), std::array<std::size_t, 2>{10, 10});
                    if (!(y[2] <= T(10) * tol))
                        return std::nullopt;
                    return sv.outward(h, srf, point<T, 2>{y[0], y[1]});
                }
                catch (const std::exception &)
                {
                    return std::nullopt;
                }
            };
            const auto a = m.vertex(ends[0]).pnt, b = m.vertex(ends[1]).pnt;
            const auto na = normal(a), nb = normal(b);
            if (!na || !nb)
                return false;
            // the face of the middle holding the midpoint of AB, and its outward normal there
            const point<T, 3> c = (a + b) / T(2);
            std::optional<point<T, 3>> nm;
            for (auto g : mid)
            {
                try
                {
                    const auto &sg = *m.face(g).surface;
                    const auto y = extrema_surf_pnt(sg, c, tol / T(100), std::array<std::size_t, 2>{10, 10});
                    const auto per = fillet_detail::periods_of(sg, tol);
                    if (classify(m, g, fillet_detail::into_face(per, classify_detail::face_uv_box(m, g), point<T, 2>{y[0], y[1]}), tol) != Location::Out)
                    {
                        nm = sv.outward(g, sg, point<T, 2>{y[0], y[1]});
                        break;
                    }
                }
                catch (const std::exception &)
                {
                    // (a point that cannot be read or classified: not counted)
                }
            }
            if (!nm)
                return false;
            // (the normals across the middle: their component along its normal taken off, a
            // drafted end read as its upright one; a normal nearly along that of the middle, a
            // face lying over the middle rather than across it, not an end)
            const point<T, 3> pa = *na - (*na * *nm) * *nm, pb = *nb - (*nb * *nm) * *nm;
            const T la = norm(pa), lb = norm(pb);
            if (!(la > T(0.5)) || !(lb > T(0.5)))
                return false;
            if (!(pa * pb < T(0)) || !(norm(cross(pa / la, pb / lb)) <= nearly_tangent<T>))
                return false;
            for (const VertexId v : ends)
            {
                bool tangent = false;
                for (auto w : m.face(h).wires)
                    for (const auto &ce : m.wire(w).coedges)
                        if (const auto &e = m.edge(ce.edge); !e.degenerate && (e.v1 == v || e.v2 == v))
                            for (auto x : sv.users(ce.edge))
                                if (x != h && !mid.contains(x))
                                    tangent = tangent || tangent_at(m, sv, h, x, m.vertex(v).pnt, tol, angular_tol);
                if (!tangent)
                    return false;
            }
            return true;
        }

        /**
         * The faces of the rounded ends in several faces across the middle (the faces mid): runs of
         * edges along the middle, two faces or more in turn, that are one round (`round_run`), read
         * as a rounded end of one face is (`rounded_end_across`): tangent at their ends A and B to
         * the faces next to them there, the middle between A and B, their normals at A and B
         * opposite once their component along the normal of the middle is taken off. And an end
         * between the sides: from it along the rim of the middle, through faces joined tangentially,
         * one way reaches a face of `faces1` first, the other a face of `faces2` (not a bend of one
         * side whose centre falls in the middle: both ways reach the same side, or stop at a sharp
         * edge; review of 770735f), no rounded end of one face on the way; of several on one way
         * between the same two faces given, the narrowest.
         */
        template <std::floating_point T>
        auto rounded_ends_in_pieces(const Model<T> &m, const blend_detail::SolidView<T> &sv, const std::array<std::set<FaceId>, 3> &sets, T tol, T angular_tol)
            -> std::set<FaceId>
        {
            const auto &mid = sets[1];
            struct Candidate
            {
                std::set<FaceId> faces;
                T chord{};
                std::array<EdgeId, 2> reached; ///< the rim edges of the faces given reached each way
            };
            std::vector<Candidate> found;
            std::vector<RimEdge> rim;
            for (auto g : mid)
                for (auto w : m.face(g).wires)
                    for (const auto &ce : m.wire(w).coedges)
                        if (const auto &e = m.edge(ce.edge); !e.degenerate)
                            if (const auto us = sv.users(ce.edge); us.size() == 2 && mid.contains(us[0]) != mid.contains(us[1]))
                            {
                                const bool fwd = ce.orient == Orientation::Forward;
                                rim.push_back(RimEdge{ce.edge, mid.contains(us[0]) ? us[1] : us[0], fwd ? e.v1 : e.v2, fwd ? e.v2 : e.v1});
                            }
            // (one way round: where the uses of two faces of the middle run apart, the runs stop there)
            auto next = [&](const RimEdge &x) -> const RimEdge * {
                const RimEdge *n = nullptr;
                for (const auto &y : rim)
                    if (y.v1 == x.v2 && y.edge != x.edge)
                    {
                        if (n)
                            return nullptr;
                        n = &y;
                    }
                return n;
            };
            for (const auto &first : rim)
            {
                std::vector<RimEdge> run{first};
                std::set<FaceId> faces{first.face};
                const auto na = normal_on(m, sv, first.face, first.edge, first.v1);
                if (!na)
                    continue;
                while (run.size() < rim.size())
                {
                    const auto *n = next(run.back());
                    if (!n || n->edge == first.edge || !same_normal(normal_on(m, sv, run.back().face, run.back().edge, n->v1), normal_on(m, sv, n->face, n->edge, n->v1), angular_tol))
                        break;
                    run.push_back(*n);
                    faces.insert(n->face);
                    const auto B = m.vertex(n->v2).pnt, A = m.vertex(first.v1).pnt;
                    const auto nb = normal_on(m, sv, n->face, n->edge, n->v2);
                    if (!nb)
                        break;
                    if (faces.size() < 2)
                        continue;
                    const point<T, 3> c = (A + B) / T(2);
                    for (auto g : mid)
                        try
                        {
                            const auto &sg = *m.face(g).surface;
                            const auto y = extrema_surf_pnt(sg, c, tol / T(100), std::array<std::size_t, 2>{10, 10});
                            const auto per = fillet_detail::periods_of(sg, tol);
                            if (classify(m, g, fillet_detail::into_face(per, classify_detail::face_uv_box(m, g), point<T, 2>{y[0], y[1]}), tol) == Location::Out)
                                continue;
                            const auto nm = sv.outward(g, sg, point<T, 2>{y[0], y[1]});
                            const point<T, 3> pa = *na - (*na * nm) * nm, pb = *nb - (*nb * nm) * nm;
                            const T la = norm(pa), lb = norm(pb);
                            if (!(la > T(0.5)) || !(lb > T(0.5)) || !(pa * pb < T(0)) || !(norm(cross(pa / la, pb / lb)) <= nearly_tangent<T>))
                                break;
                            // tangent to the faces before and after, across the edges of the rim there
                            const auto before = std::ranges::find(rim, first.v1, &RimEdge::v2);
                            const auto *after = next(*n);
                            if (before == rim.end() || !after || faces.contains(before->face) || faces.contains(after->face) ||
                                !same_normal(normal_on(m, sv, before->face, before->edge, first.v1), na, angular_tol) || !same_normal(nb, normal_on(m, sv, after->face, after->edge, n->v2), angular_tol) ||
                                !round_run(m, sv, std::span<const RimEdge>{run}, tol, angular_tol))
                                break;
                            found.push_back(Candidate{faces, norm(B - A), {}});
                            // (each way along the rim, through faces joined tangentially: the set of
                            // the first face given met, none at a sharp edge or a rounded end of one face)
                            auto walk = [&](bool forward) -> std::pair<int, EdgeId> {
                                const RimEdge *x = forward ? next(*n) : &*before;
                                const RimEdge *from = forward ? n : &first;
                                for (std::size_t steps = 0; x && steps < rim.size(); ++steps)
                                {
                                    const VertexId at = forward ? x->v1 : x->v2;
                                    if (!same_normal(normal_on(m, sv, from->face, from->edge, at), normal_on(m, sv, x->face, x->edge, at), angular_tol))
                                        return {-1, EdgeId{}};
                                    if (sets[0].contains(x->face))
                                        return {0, x->edge};
                                    if (sets[2].contains(x->face))
                                        return {2, x->edge};
                                    if (!faces.contains(x->face) && rounded_end_across(m, sv, x->face, mid, tol, angular_tol))
                                        return {-1, EdgeId{}};
                                    from = x;
                                    if (forward)
                                        x = next(*x);
                                    else
                                    {
                                        const auto it = std::ranges::find(rim, x->v1, &RimEdge::v2);
                                        x = it == rim.end() ? nullptr : &*it;
                                    }
                                }
                                return {-1, EdgeId{}};
                            };
                            const auto [s0, e0] = walk(false);
                            const auto [s1, e1] = walk(true);
                            if (s0 < 0 || s1 < 0 || s0 == s1)
                                found.pop_back();
                            else
                                found.back().reached = {std::min(e0, e1), std::max(e0, e1)};
                            break;
                        }
                        catch (const std::exception &)
                        {
                            // (a point that cannot be read or classified: not counted)
                        }
                }
            }
            // of several between the same faces given, the narrowest (the end of a rib, not a bend
            // of its flank that also separates them)
            std::set<FaceId> r;
            for (const auto &c : found)
                if (std::ranges::none_of(found, [&](const Candidate &o) { return o.reached == c.reached && o.chord < c.chord; }))
                    r.insert(c.faces.begin(), c.faces.end());
            return r;
        }

        /**
         * The faces missing from the sets f (F1, M, F2) for each to hold its whole tangent chain
         * along the middle: a face next to a face of the middle, not given, tangent to it along
         * their edge (the middle goes on: added to it), or tangent to a face of one side across
         * an edge, its edges with the middle away from the other side (from the edges between the
         * faces joined tangentially to the middle and to the other side: that side goes on past
         * the faces given, added to it). A face tangent to both sides, or whose edge with the
         * middle reaches the other side, is an end face (a rounded end, an end tangent to one side
         * only), not added. Repeated until
         * nothing is added: the faces to add to each set.
         */
        template <std::floating_point T>
        auto missing_faces(const Model<T> &m, const blend_detail::SolidView<T> &sv, std::array<std::set<FaceId>, 3> f, T tol, T angular_tol)
            -> std::array<std::vector<FaceId>, 3>
        {
            using face_blend_detail::smooth;
            std::array<std::vector<FaceId>, 3> add;
            auto given = [&](FaceId h) { return f[0].contains(h) || f[1].contains(h) || f[2].contains(h); };
            // the faces joined tangentially to each set (across edges where they are tangent); a
            // side stops at a rounded end across the middle (`rounded_end_across`: its chain went
            // round it to the other side, both then reaching each other and nothing added)
            // (or at one in several faces, PR 7c)
            std::map<FaceId, bool> across;
            const auto in_pieces = rounded_ends_in_pieces(m, sv, f, tol, angular_tol);
            auto stop = [&](std::size_t k, FaceId h) {
                if (k == 1)
                    return false;
                if (in_pieces.contains(h))
                    return true;
                if (!across.contains(h))
                    across[h] = rounded_end_across(m, sv, h, f[1], tol, angular_tol);
                return across[h];
            };
            auto joined = [&](std::size_t k) {
                const std::set<FaceId> &from = f[k];
                std::set<FaceId> r = from;
                std::vector<FaceId> todo{from.begin(), from.end()};
                while (!todo.empty())
                {
                    const auto g = todo.back();
                    todo.pop_back();
                    for (auto w : m.face(g).wires)
                        for (const auto &ce : m.wire(w).coedges)
                            if (!m.edge(ce.edge).degenerate)
                                for (auto h : sv.users(ce.edge))
                                    if (h != g && !r.contains(h) && smooth(m, sv, ce.edge, g, h, angular_tol) && !stop(k, h))
                                        r.insert(h), todo.push_back(h);
                }
                return r;
            };
            const std::array<std::set<FaceId>, 3> near{joined(0), joined(1), joined(2)};
            for (bool grew = true; grew;)
            {
                grew = false;
                std::vector<std::tuple<FaceId, EdgeId, FaceId>> around;
                for (auto g : f[1])
                    for (auto w : m.face(g).wires)
                        for (const auto &ce : m.wire(w).coedges)
                            if (!m.edge(ce.edge).degenerate)
                                for (auto h : sv.users(ce.edge))
                                    if (h != g && !given(h))
                                        around.emplace_back(h, ce.edge, g);
                for (const auto &[h, e, g] : around)
                {
                    if (given(h) || in_pieces.contains(h))
                        continue;
                    std::size_t to = 3;
                    if (smooth(m, sv, e, g, h, angular_tol))
                        to = 1;
                    else
                    {
                        // (tangent to a side across an edge; its edges with the middle reaching the
                        // edges of the middle with the other side: an end face, rounded or not)
                        std::array<bool, 2> tangent{}, reaches{};
                        std::set<VertexId> along_middle;
                        for (auto w : m.face(h).wires)
                            for (const auto &ce : m.wire(w).coedges)
                                if (!m.edge(ce.edge).degenerate)
                                    for (auto x : sv.users(ce.edge))
                                    {
                                        if (f[1].contains(x))
                                            along_middle.insert(m.edge(ce.edge).v1), along_middle.insert(m.edge(ce.edge).v2);
                                        for (std::size_t k = 0; k < 2; ++k)
                                            if (x != h && f[2 * k].contains(x))
                                                tangent[k] = tangent[k] || smooth(m, sv, ce.edge, x, h, angular_tol);
                                    }
                        // (the faces joined tangentially to each set, the borders between them)
                        for (auto g2 : near[1])
                            for (auto w : m.face(g2).wires)
                                for (const auto &ce : m.wire(w).coedges)
                                    for (auto x : sv.users(ce.edge))
                                        for (std::size_t k = 0; k < 2; ++k)
                                            if (near[2 * k].contains(x) && (along_middle.contains(m.edge(ce.edge).v1) || along_middle.contains(m.edge(ce.edge).v2)))
                                                reaches[k] = true;
                        if (tangent[0] && !tangent[1] && !reaches[1])
                            to = 0;
                        else if (tangent[1] && !tangent[0] && !reaches[0])
                            to = 2;
                    }
                    if (to < 3)
                    {
                        f[to].insert(h);
                        add[to].push_back(h);
                        grew = true;
                    }
                }
            }
            return add;
        }

        /// A face of the first side and one of the second joined tangentially along an edge that
        /// ends on the middle: both on one flank (`full_round_sets` and `chain_setup`: refused as
        /// such, code review of PR 7b; the sides of a blade meeting tangentially at its leading
        /// edge, away from the middle, are not).
        template <std::floating_point T>
        auto one_flank(const Model<T> &m, const blend_detail::SolidView<T> &sv, const std::set<FaceId> &f1, const std::set<FaceId> &mid, const std::set<FaceId> &f2,
                       T angular_tol, bool ends_skipped = false) -> std::optional<std::array<FaceId, 2>>
        {
            std::set<VertexId> on_mid;
            for (auto g : mid)
                for (auto v : explore<VertexId>(m, ShapeId{g}))
                    on_mid.insert(v);
            // (the faces of a set joined tangentially to the other set along such an edge)
            auto across = [&](FaceId g, const std::set<FaceId> &to) {
                std::vector<FaceId> r;
                for (auto w : m.face(g).wires)
                    for (const auto &ce : m.wire(w).coedges)
                        if (const auto &ed = m.edge(ce.edge); !ed.degenerate && (on_mid.contains(ed.v1) || on_mid.contains(ed.v2)))
                            for (auto h : sv.users(ce.edge))
                                if (h != g && to.contains(h) && face_blend_detail::smooth(m, sv, ce.edge, g, h, angular_tol))
                                    r.push_back(h);
                return r;
            };
            for (auto g : f1)
                for (auto h : across(g, f2))
                    // (`ends_skipped`: a face also joined so to its own set, a rounded end given in a
                    // set, left to the refusal of `fillet_full_round` that names it)
                    if (!ends_skipped || (across(g, f1).empty() && across(h, f2).empty()))
                        return std::array<FaceId, 2>{g, h};
            return std::nullopt;
        }

        inline constexpr const char *one_flank_refusal =
            "a face of faces1 and a face of faces2 joined tangentially along an edge that ends on the middle: they are on one side (faces1 and faces2 are the faces on "
            "either side of the middle, faces2 across the middle from faces1)";

        /// The faces given as F1, M and F2 checked as given: the solid, the faces, the options (`setup` and `chain_setup`).
        template <std::floating_point T>
        void check_given(const Model<T> &m, SolidId s, const std::array<std::span<const FaceId>, 3> &given, const FilletOptions<T> &o, const std::string &op)
        {
            using fillet_detail::refuse;
            if (!m.alive(s))
                refuse<T>(BuildErrc::InvalidId, op, "dead or invalid solid", {s});
            for (const auto &fs : given)
            {
                if (fs.empty())
                    refuse<T>(BuildErrc::InvalidId, op, "no face on a side or in the middle");
                for (auto g : fs)
                    if (!m.alive(g))
                        refuse<T>(BuildErrc::InvalidId, op, "dead or invalid face", {g});
            }
            fillet_detail::check_options(o, op, EdgeId{});
            if (o.section.kind != SectionKind::Circular)
                refuse<T>(BuildErrc::InvalidBounds, op, "a conic or G2 section (a full round has the arc of circle through its three contacts)");
            if (!o.setbacks.empty())
                refuse<T>(BuildErrc::InvalidBounds, op, "setbacks (a full round ends on the end faces of its middle face)");
            const blend_detail::SolidView<T> sv{m, s};
            for (const auto &fs : given)
                for (auto g : fs)
                    if (!sv.uses.contains(g))
                        refuse<T>(BuildErrc::InvalidId, op, "a face given that is not a face of the solid", {g});
        }

        /**
         * The sets f (F1, M, F2) checked as sets (PR 7; one face each too): not the same faces as
         * both sides; no face of a side tangent to both sides (a rounded end: left out); each set
         * holding its whole tangent chain along the middle (`missing_faces`). Where faces are
         * missing, the refusal names them set by set, in a stable form ("add to faces1
         * FaceId(i), FaceId(j); and to middle …; and to faces2 …", the faces in `shapes` in that
         * order), its reason that of a chain blended in part (round a loop too, PR 7b); unless the
         * operation takes one face each (`full_round_geometry` of one face each: give the sets to
         * `fillet_full_round`, or as lists to `full_round_geometry`).
         */
        template <std::floating_point T>
        void check_sets(const Model<T> &m, const blend_detail::SolidView<T> &sv, const std::array<std::set<FaceId>, 3> &f, const FilletOptions<T> &o,
                        const std::string &op, bool one_each)
        {
            using face_blend_detail::smooth;
            if (!one_each && f[0] == f[2] && f[0].size() > 1)
                blend_detail::refuse<T>(op,
                                        "the same faces given as both sides: faces1 and faces2 are the faces on either side of the middle; a face on "
                                        "both sides (a blade of one patch) in several faces is not handled: give one face on each side and one in the "
                                        "middle (unify_faces merges the faces that lie on one surface)",
                                        std::vector<ShapeId>(f[0].begin(), f[0].end()));
            // a face of a side tangent to the faces of both sides, turning from one to the other (its
            // outward normals there opposite): the rounded end at an end of the middle
            // (its tangent edges ending on a face of the middle only, as those of an end face: the
            // patches of a blade whose sides meet tangentially at its leading edge are not, code
            // review of PR 7)
            auto touches_middle = [&](const Edge<T> &ed) {
                for (const VertexId v : {ed.v1, ed.v2})
                    for (auto x : sv.edges_at(v))
                        for (auto h : sv.users(x))
                            if (f[1].contains(h))
                                return true;
                return false;
            };
            if (f[0] != f[2])
                for (std::size_t k : {std::size_t{0}, std::size_t{2}})
                    for (auto g : f[k])
                    {
                        std::array<std::optional<point<T, 3>>, 2> n; // (its normal along a tangent edge with F1, with F2)
                        for (auto w : m.face(g).wires)
                            for (const auto &ce : m.wire(w).coedges)
                                if (const auto &ed = m.edge(ce.edge); !ed.degenerate && ce.pcurve)
                                    for (auto h : sv.users(ce.edge))
                                        for (std::size_t j = 0; j < 2; ++j)
                                            if (h != g && f[2 * j].contains(h) && touches_middle(ed) && smooth(m, sv, ce.edge, g, h, o.angular_tol))
                                            {
                                                const auto uv = ce.pcurve->value((ed.u1 + ed.u2) / T(2));
                                                n[j] = sv.outward(g, *m.face(g).surface, uv);
                                            }
                        if (n[0] && n[1] && *n[0] * *n[1] < T(0))
                            blend_detail::refuse<T>(op,
                                                    std::format("{} given in {} is tangent to both sides, turning from one to the other (a rounded end at "
                                                                "an end of the middle, closed by the sphere of the last ball): leave it out of {}",
                                                                named(g), k == 0 ? "faces1" : "faces2", k == 0 ? "faces1" : "faces2"),
                                                    {g});
                    }
            // (a face of each side on one flank, after a rounded end given in a set: code review of
            // PR 7b; it was refused as a middle face with holes)
            if (f[0] != f[2])
                if (const auto x = one_flank(m, sv, f[0], f[1], f[2], o.angular_tol))
                    fillet_detail::refuse<T>(BuildErrc::InvalidId, op, one_flank_refusal, {(*x)[0], (*x)[1]});
            const auto add = missing_faces(m, sv, f, o.tol, o.angular_tol);
            if (add[0].empty() && add[1].empty() && add[2].empty())
                return;
            static constexpr std::array<const char *, 3> names{"faces1", "middle", "faces2"};
            std::vector<ShapeId> shapes;
            for (std::size_t k = 0; k < 3; ++k)
                shapes.insert(shapes.end(), add[k].begin(), add[k].end());
            std::string list;
            bool first = true;
            for (std::size_t k = 0; k < 3; ++k)
            {
                if (add[k].empty())
                    continue;
                list += std::string(first ? "" : "; and ") + "to " + names[k] + " ";
                first = false;
                for (std::size_t i = 0; i < add[k].size(); ++i)
                    list += (i == 0 ? "" : ", ") + named(add[k][i]);
            }
            const std::string what = "the sides or the middle go on tangentially past the faces given (a side or the middle stops inside a chain of "
                                     "faces joined tangentially): ";
            // (one face each: the same reason as a set given in part, code review of PR 7b)
            if (one_each)
                fillet_detail::refuse<T>(BuildErrc::NonGeneric, RefusalReason::PartialChain, op,
                                        what + "this operation takes one face each; give the sets of faces to fillet_full_round (or as lists to "
                                                   "full_round_geometry), the faces added (" +
                                            list + ")",
                                        std::move(shapes));
            fillet_detail::refuse<T>(BuildErrc::NonGeneric, RefusalReason::PartialChain, op, what + "add " + list, std::move(shapes));
        }

        /**
         * The faces given checked, the guide and the ends of the middle face (file header for
         * the refusals).
         */
        template <std::floating_point T>
        auto setup(const Model<T> &m, SolidId s, std::span<const FaceId> faces1, std::span<const FaceId> middle, std::span<const FaceId> faces2,
                   const FilletOptions<T> &o, const std::string &op, std::optional<bool> one_each = std::nullopt) -> Setup<T>
        {
            using fillet_detail::refuse;
            check_given(m, s, std::array<std::span<const FaceId>, 3>{faces1, middle, faces2}, o, op);
            const blend_detail::SolidView<T> sv{m, s};
            if (faces1.size() != 1 || middle.size() != 1 || faces2.size() != 1)
                blend_detail::refuse<T>(op, "sides or a middle of several faces (full_round_geometry takes one face on each side and one in the middle; "
                                            "fillet_full_round takes sets of faces)",
                                        {faces1.front(), middle.front(), faces2.front()});
            Setup<T> q;
            q.f = {faces1.front(), middle.front(), faces2.front()};
            if (q.f[0] == q.f[1] || q.f[1] == q.f[2])
                refuse<T>(BuildErrc::InvalidId, op, "a face given both as a side and as the middle face", {q.f[1]});
            // (a side or the middle that goes on tangentially past its face: the faces to give, PR 7)
            check_sets(m, sv, std::array<std::set<FaceId>, 3>{{{q.f[0]}, {q.f[1]}, {q.f[2]}}}, o, op, one_each.value_or(op == "full_round_geometry"));
            // one face on both sides (a blade of one patch, a U swept from one curve): its two
            // edges with the middle face, the guide the first of them
            q.one = q.f[0] == q.f[2];
            if (q.one)
            {
                const auto common = blend_detail::common_edges(m, sv, std::array<std::set<FaceId>, 2>{std::set<FaceId>{q.f[1]}, std::set<FaceId>{q.f[0]}});
                if (common.size() != 2)
                    refuse<T>(BuildErrc::InvalidId, op,
                              "the same face on both sides, which does not meet the middle face along two edges (one on each side of it)", {q.f[0], q.f[1]});
                q.guide = {*common.begin(), *std::next(common.begin())};
            }
            else
                for (std::size_t k = 0; k < 2; ++k)
                {
                    const FaceId side = q.f[2 * k];
                    const auto common = blend_detail::common_edges(m, sv, std::array<std::set<FaceId>, 2>{std::set<FaceId>{q.f[1]}, std::set<FaceId>{side}});
                    if (common.empty())
                        refuse<T>(BuildErrc::InvalidId, op, "the middle face has no edge with a side (the middle: the face between the two sides, next to both)",
                                  {q.f[1], side});
                    if (common.size() != 1)
                        blend_detail::refuse<T>(op, "the middle face meets a side along several edges (not handled)", {q.f[1], side});
                    q.guide[k] = *common.begin();
                }
            // M round a loop (§ 3.5 of the stage, PR 4): both its edges with the sides closed; M a
            // ring of two wires (the top of a tube), or one wire closed by seams (the rim of a disc)
            const std::array<bool, 2> loop{m.edge(q.guide[0]).v1 == m.edge(q.guide[0]).v2, m.edge(q.guide[1]).v1 == m.edge(q.guide[1]).v2};
            if (loop[0] != loop[1])
                blend_detail::refuse<T>(op, "a middle face whose edge with one side is closed, with the other not (not handled)", {q.f[1]});
            q.closed = loop[0];
            const auto &mw = m.face(q.f[1]).wires;
            const bool ring = q.closed && mw.size() == 2 && std::ranges::all_of(mw, [&](WireId w) {
                const auto &cs = m.wire(w).coedges;
                return cs.size() == 1 && (cs.front().edge == q.guide[0] || cs.front().edge == q.guide[1]);
            });
            if (mw.size() != 1 && !ring)
                blend_detail::refuse<T>(op, "a middle face with holes (not handled: split it)", {q.f[1]});
            // the sides along their edges with M, and whether M is convex there
            std::array<bool, 2> convex{};
            for (std::size_t k = 0; k < 2; ++k)
            {
                const auto st = fillet_detail::setup(m, s, q.guide[k], op);
                convex[k] = st.convex;
                for (const auto &sd : st.sides)
                    if (sd.face != q.f[1])
                        q.side[2 * k] = sd;
                    else if (k == 0)
                        q.side[1] = sd;
            }
            if (convex[0] != convex[1])
                blend_detail::refuse<T>(op, "a middle face convex along a side and concave along the other (no ball touches the three faces on one side of them)",
                                        {q.f[1]});
            q.convex = convex[0];
            // the uses of the guide and of the other edge by M
            std::array<Orientation, 2> use{};
            for (auto w : mw)
                for (const auto &ce : m.wire(w).coedges)
                    for (std::size_t k = 0; k < 2; ++k)
                        if (ce.edge == q.guide[k])
                            use[k] = ce.orient;
            // M runs along the other edge against the guide: as edges, the same way when their uses by M differ
            q.same = use[0] != use[1];
            if (ring)
                return q;
            // the wire of M: the guide, the edges at its end, the other edge, the edges at its start
            const auto &cs = m.wire(mw.front()).coedges;
            const std::size_t n = cs.size();
            std::size_t i0 = n, i1 = n;
            for (std::size_t i = 0; i < n; ++i)
            {
                if (cs[i].edge == q.guide[0])
                    i0 = i;
                if (cs[i].edge == q.guide[1])
                    i1 = i;
            }
            const bool fwd = cs[i0].orient == Orientation::Forward;
            for (std::size_t i = (i0 + 1) % n; i != i1; i = (i + 1) % n)
                q.ends[fwd ? 1 : 0].push_back(cs[i].edge);
            for (std::size_t i = (i1 + 1) % n; i != i0; i = (i + 1) % n)
                q.ends[fwd ? 0 : 1].push_back(cs[i].edge);
            if (q.closed)
            {
                // (between the two closed edges, the seams of M only: no end face)
                for (const auto &run : q.ends)
                    for (auto e : run)
                        if (std::ranges::count_if(cs, [&](const CoEdge<T> &x) { return x.edge == e; }) != 2)
                            blend_detail::refuse<T>(op, "a middle face round a loop with an edge between its two closed edges that is not a seam (not handled)",
                                                    {q.f[1], e});
                return q;
            }
            end_faces(m, sv, q, std::set<FaceId>{}, o, op);
            return q;
        }

        /// The direction of the side sd away from its edge at t, in the plane across the unit tangent te of the edge there.
        template <std::floating_point T>
        auto away(const fillet_detail::Side<T> &sd, T t, const point<T, 3> &te) -> point<T, 3>
        {
            const auto uv = sd.pcurve->value(t);
            const auto su = sd.surface->value(uv[0], uv[1], 1, 0), sv = sd.surface->value(uv[0], uv[1], 0, 1);
            // the face is on the left of its co-edge in (u, v)
            auto d = sd.pcurve->value(t, 1);
            if (!sd.forward)
                d = T(-1) * d;
            auto b = (-d[1]) * su + d[0] * sv;
            b = b - (b * te) * te;
            return fillet_detail::unit(b);
        }

        /// The step of the parameters of the surface s at uv that moves its point by d (least squares in its tangent plane).
        template <std::floating_point T>
        auto moved(const Surface<T, 3> &s, const point<T, 2> &uv, const point<T, 3> &d) -> point<T, 2>
        {
            const auto su = s.value(uv[0], uv[1], 1, 0), sv = s.value(uv[0], uv[1], 0, 1);
            const T a = su * su, b = su * sv, c = sv * sv, det = a * c - b * b;
            if (!(det > T(1e-24) * a * c))
                return uv;
            const T x = su * d, y = sv * d;
            return {uv[0] + (c * x - b * y) / det, uv[1] + (a * y - b * x) / det};
        }

        /**
         * The larger principal curvature of the surface s at uv toward `toward` (a unit vector off
         * the surface: toward the ball) and its direction in space: the larger root of
         * (EG - F^2) k^2 - (EN + GL - 2FM) k + (LN - M^2) = 0, the second fundamental form taken
         * along `toward`.
         */
        template <std::floating_point T>
        auto most_bending(const Surface<T, 3> &s, const point<T, 2> &uv, const point<T, 3> &toward) -> std::pair<T, point<T, 3>>
        {
            const auto su = s.value(uv[0], uv[1], 1, 0), sv = s.value(uv[0], uv[1], 0, 1);
            const auto suu = s.value(uv[0], uv[1], 2, 0), suv = s.value(uv[0], uv[1], 1, 1), svv = s.value(uv[0], uv[1], 0, 2);
            const T E = su * su, F = su * sv, G = sv * sv, L = suu * toward, M = suv * toward, N = svv * toward;
            const T a = E * G - F * F, b = E * N + G * L - T(2) * F * M, c = L * N - M * M;
            if (!(a > T(0)))
                return {T(0), point<T, 3>{}};
            const T disc = std::max(T(0), b * b - T(4) * a * c);
            const T k = (b + std::sqrt(disc)) / (T(2) * a);
            // (L - k E) du + (M - k F) dv = 0, or (M - k F) du + (N - k G) dv = 0
            point<T, 2> w{M - k * F, -(L - k * E)};
            if (std::abs(w[0]) + std::abs(w[1]) < T(1e-12) * (std::abs(L) + std::abs(M) + std::abs(N) + T(1e-300)))
                w = {N - k * G, -(M - k * F)};
            auto d = w[0] * su + w[1] * sv;
            if (norm(d) > T(0))
                d = d / norm(d);
            return {k, d};
        }

        /// The interior knots of the B-spline surface s (or seen past its seam) in the direction d where it is less than C^c.
        template <std::floating_point T>
        auto surface_knots_below(const Surface<T, 3> &s, std::size_t d, std::size_t c) -> std::vector<T>
        {
            const Surface<T, 3> *base = &s;
            if (const auto *w = dynamic_cast<const SeamlessSurface<T> *>(base))
                base = w->basis().get();
            auto go = [&](const auto &bs) { return d == 0 ? fillet_detail::weak_knots(bs.knotsFlatsU(), bs.degreeU(), c) : fillet_detail::weak_knots(bs.knotsFlatsV(), bs.degreeV(), c); };
            if (const auto *b = dynamic_cast<const BSSurface<T, 3> *>(base))
                return go(*b);
            if (const auto *b = dynamic_cast<const BSSurfaceRational<T, 3> *>(base))
                return go(*b);
            return {};
        }

        /**
         * The normal curvature of the surface s at uv in the direction d (in space, projected on
         * its tangent plane), positive where it bends toward `toward` (a unit vector off the
         * surface: toward the ball). Zero where the direction or the frame degenerates.
         */
        template <std::floating_point T>
        auto bending(const Surface<T, 3> &s, const point<T, 2> &uv, const point<T, 3> &d, const point<T, 3> &toward) -> T
        {
            const auto su = s.value(uv[0], uv[1], 1, 0), sv = s.value(uv[0], uv[1], 0, 1);
            const T A = su * su, B = su * sv, C = sv * sv, det = A * C - B * B;
            if (!(det > T(1e-24) * A * C))
                return T(0);
            const T x = su * d, y = sv * d;
            const T w0 = (C * x - B * y) / det, w1 = (A * y - B * x) / det;
            const auto dd = w0 * su + w1 * sv;
            if (!(dd * dd > T(0)))
                return T(0);
            const auto suu = s.value(uv[0], uv[1], 2, 0), suv = s.value(uv[0], uv[1], 1, 1), svv = s.value(uv[0], uv[1], 0, 2);
            return ((w0 * w0) * suu + (T(2) * w0 * w1) * suv + (w1 * w1) * svv) * toward / (dd * dd);
        }

        /**
         * Where the march of a full round stops: the first of the three faces of q (0, 1, 2) bent
         * along its edge with M more than a ball of radius r, toward the ball (`sign`, +1 or -1
         * by face), within `reach` of the point p of the guide where it stops, and that radius of
         * curvature; none otherwise. Around the station that failed and at the radius of the
         * ball there, not along the whole edges at the radius of the first ball: where the radius
         * varies, a face much bent far away would be named in place of "no ball" (follow-up of
         * the code review of PR 4).
         */
        template <std::floating_point T>
        auto fold_near(const Model<T> &m, const Setup<T> &q, const std::array<T, 3> &sign, const point<T, 3> &p, T reach, T r)
            -> std::optional<std::pair<std::size_t, T>>
        {
            for (std::size_t k = 0; k < 3; ++k)
            {
                const auto &sd = q.side[k];
                const auto &e = m.edge(k == 2 ? q.guide[1] : q.guide[0]);
                for (int i = 0; i <= 2048; ++i)
                {
                    const T t = e.u1 + (e.u2 - e.u1) * T(i) / T(2048);
                    if (norm(e.curve->value(t) - p) > reach)
                        continue;
                    const auto uv = sd.pcurve->value(t);
                    const auto toward = sign[k] * normal_direction(*sd.surface, uv[0], uv[1]);
                    const auto d1 = e.curve->value(t, 1);
                    if (const T kb = bending(*sd.surface, uv, d1 / norm(d1), toward); kb > (T(1) + T(1e-6)) / r)
                        return std::pair{k, T(1) / kb};
                }
            }
            return std::nullopt;
        }

        /**
         * A seam to move round a loop (PR 5 of stage 8): two closed sides whose contacts cross their
         * seams at different stations. The loop starts where the contact of one side crosses its
         * seam; the other side, `side` (0: F1, 2: F2), gets its seam moved on the copy to the
         * parameter `u0` of its direction `d` (the parameter of its contact there), its surface
         * then over [u0, u0 + period] in d, and its contact given in those parameters.
         */
        template <std::floating_point T>
        struct SeamMove
        {
            bool wanted{};
            std::size_t side{2}, d{};
            T u0{}, period{};
        };

        /// The edge of the end face `end` at the vertex v other than the edges `run` (its edges with M): its edge with a side there.
        template <std::floating_point T>
        auto other_edge_at(const Model<T> &m, FaceId end, const std::vector<EdgeId> &run, VertexId v) -> EdgeId
        {
            for (auto w : m.face(end).wires)
                for (const auto &ce : m.wire(w).coedges)
                    if (const auto &x = m.edge(ce.edge); !std::ranges::contains(run, ce.edge) && !x.degenerate && (x.v1 == v || x.v2 == v))
                        return ce.edge;
            return EdgeId{};
        }

        /**
         * The rounded end of the full round rb at the end k of its guide (`Setup::cap`, PR 6 of
         * stage 8): the last ball, at the station t* where the contact on F1 crosses the edge
         * between the end face E and F1, touching E along the circle through its contacts on the
         * sides (centred on the axis of E). Checked, whatever the surface of E (a B-spline of
         * revolution passes): the contact on F2 at t* on the edge between E and F2 (E coaxial with
         * the ball), the circle through both contacts tangent to E at the first (n x the edge: a
         * parallel of E, the edge a meridian), at 9 points of its arc toward the end, on E within
         * tol, the normal of E along the radius of the ball within `angular_tol`, inside E; the
         * sphere framed with its poles and its seam off the cap (between the section of the fillet
         * at t* and that arc). `ball(t)`: the ball of the station at t. An end in several faces (PR 7c):
         * the arc cut at the edges between them, each part checked on its face.
         */
        template <std::floating_point T, typename BallAt>
        auto cap_of(const Model<T> &m, const Setup<T> &q, const EdgeBlend<T> &rb, std::size_t k, const Curve<T, 3> &guide, BallAt &&ball, const FilletOptions<T> &o,
                    const std::string &op, CapMeasure<T> *measure = nullptr) -> BlendCap<T>
        {
            using fillet_detail::unit;
            constexpr T pi = std::numbers::pi_v<T>;
            const T tol = o.tol;
            const FaceId end = q.end_face[k];
            const auto &ends = q.end_faces[k];
            const FaceId last = ends.back();
            std::vector<ShapeId> involved{q.f[1]};
            involved.insert(involved.end(), ends.begin(), ends.end());
            const auto &run = q.ends[k];
            const auto &g1 = m.edge(q.guide[0]), &g2 = m.edge(q.guide[1]);
            const VertexId w1 = k == 0 ? g1.v1 : g1.v2;
            // (the vertex of the other edge of M at that end)
            VertexId w2;
            for (const VertexId x : {g2.v1, g2.v2})
                if (std::ranges::any_of(run, [&](EdgeId e) { return m.edge(e).v1 == x || m.edge(e).v2 == x; }))
                    w2 = x;
            if (!w2.valid())
                blend_detail::refuse<T>(op, "a rounded end whose edges with the middle face do not join its edges with the sides (not handled)", involved);
            auto with = [&](ShapeId x) {
                auto r = involved;
                r.push_back(x);
                return r;
            };
            const std::array<EdgeId, 2> side{other_edge_at(m, end, run, w1), other_edge_at(m, last, run, w2)};
            if (!side[0].valid() || !side[1].valid())
                blend_detail::refuse<T>(op, "a rounded end without edges with the sides (not handled)", involved);
            const T t_end = k == 0 ? g1.u1 : g1.u2;
            // t*: the contact on F1 crossing the edge between E and F1
            const auto &es = m.edge(side[0]);
            const auto start = fillet_detail::edge_point(es, rb.contacts[0].curve->value(t_end));
            const auto x = blend_detail::crossing(*rb.contacts[0].curve, *es.curve, t_end, start[0], tol);
            if (!x || !((*x)[0] >= rb.a && (*x)[0] <= rb.b))
                blend_detail::refuse<T>(op,
                                        "a rounded end whose edge with the first side the contact of the full round does not cross (not handled); "
                                        "fillet the edges of the middle face instead, at a radius under half its width",
                                        with(side[0]));
            // (the contact crossing that edge beyond its ends: the end face higher, or lower, than the ball there)
            if (const T eps = T(1e-9) * (es.u2 - es.u1); !((*x)[1] >= es.u1 - eps && (*x)[1] <= es.u2 + eps))
                blend_detail::refuse<T>(op,
                                        "the circle where the last ball touches the end face leaves it (the end face ends higher or lower than the ball "
                                        "there); fillet the edges of the middle face instead, at a radius under half its width",
                                        involved);
            BlendCap<T> cap;
            cap.t = (*x)[0];
            cap.face = end;
            const auto bl = ball(cap.t);
            const auto &C = bl.c;
            const T r = bl.r;
            const auto &P1 = bl.p[0], &P2 = bl.p[2], &PM = bl.p[1];
            // what to do with a gap g over tol (or a turn over angular_tol): within `nearly_tangent`
            // of the radius (of tangent), raise the tolerance over it; beyond, not a rounded end
            const auto fillet_instead = std::string("fillet the edges of the middle face instead, at a radius under half its width");
            auto advice = [&](const char *option, T value, bool loose) {
                if (loose)
                    return std::format("an end face meant as rounded, raise {} over {:.3g}; otherwise ", option, value) + fillet_instead;
                return "the end face is not of revolution about the axis of the ball: a rounded end does not apply; " + fillet_instead;
            };
            // the contact on F2 on its edge with E: E coaxial with the ball (sides of the same draft)
            const T d2 = fillet_detail::edge_point(m.edge(side[1]), P2)[1];
            if (!measure && !(d2 <= tol))
                blend_detail::refuse<T>(op,
                                        std::format("a rounded end not coaxial with the last ball (sides of different drafts?): the contact on the second side "
                                                    "meets the end face {:.3g} away from its edge with it, over tol = {:.3g}; ",
                                                    d2, tol) +
                                            advice("tol", d2, d2 <= nearly_tangent<T> * r),
                                        with(q.f[2]));
            // the circle through P1 and P2, tangent at P1 to E across its edge with F1
            const auto te = unit(es.curve->value(fillet_detail::edge_point(es, P1)[0], 1));
            const auto tc = unit(cross(unit(P1 - C), te));
            auto nc = cross(tc, P2 - P1);
            if (!(norm(nc) > T(1e-9) * (T(1) + norm(P2 - P1))))
                blend_detail::refuse<T>(op, "a rounded end whose contacts on the sides are aligned with the end face", involved);
            nc = unit(nc);
            const auto O = C - ((C - P1) * nc) * nc;
            const T rho = norm(P1 - O);
            // (its arc from P1 to P2 toward the end: away from the middle of the guide)
            const auto out = (k == 0 ? T(-1) : T(1)) * unit(guide.value(t_end, 1));
            auto arc_of = [&](const point<T, 3> &n) {
                const auto xd = unit(P1 - O), yd = cross(n, xd);
                T th = std::atan2((P2 - O) * yd, (P2 - O) * xd);
                if (th <= T(0))
                    th += T(2) * pi;
                return std::pair{std::make_shared<EllipseCurve<T>>(rho, rho, ax2<T, 3>{{O, n, xd}}, T(0), th), th};
            };
            auto [arc, th] = arc_of(nc);
            if (!((arc->value(th / T(2)) - C) * out > T(0)))
            {
                nc = T(-1) * nc;
                std::tie(arc, th) = arc_of(nc);
            }
            // on E, tangent to it, inside it: over the arc, its ends too (a vertex of E within tol
            // of P2 but off its surface), the largest gap and turn found first, then refused with
            // them, so that raising tol or angular_tol over the values shown builds it (code review
            // of PR 6)
            // where the arc passes from a face of the end to the next: on the edge between them, the
            // nearest points of both (the arc may be off the faces within tol, PR 7c)
            std::vector<T> cuts{T(0)};
            for (std::size_t i = 0; i + 1 < ends.size(); ++i)
            {
                EdgeId between;
                for (auto w : m.face(ends[i]).wires)
                    for (const auto &ce : m.wire(w).coedges)
                        if (!m.edge(ce.edge).degenerate && std::ranges::any_of(run, [&](EdgeId x) {
                                const auto &a = m.edge(x), &b = m.edge(ce.edge);
                                return x != ce.edge && (b.v1 == a.v1 || b.v1 == a.v2 || b.v2 == a.v1 || b.v2 == a.v2);
                            }))
                            for (auto w2 : m.face(ends[i + 1]).wires)
                                if (std::ranges::contains(m.wire(w2).coedges, ce.edge, &CoEdge<T>::edge))
                                    between = ce.edge;
                if (!between.valid())
                    blend_detail::refuse<T>(op, "faces of a rounded end that do not meet along an edge (not handled)", involved);
                const auto &eb = m.edge(between);
                constexpr int ns = 64;
                T best = std::numeric_limits<T>::infinity(), at{};
                for (int s = 0; s <= ns; ++s)
                    if (const T d = fillet_detail::edge_point(eb, arc->value(th * T(s) / T(ns)))[1]; d < best)
                        best = d, at = th * T(s) / T(ns);
                const T lo = std::max(T(0), at - th / T(ns)), hi = std::min(th, at + th / T(ns));
                {
                    // (within tol of the crossing where the arc is on the faces; the nearest point sampled kept otherwise, refused if off the edge)
                    const auto u0 = fillet_detail::edge_point(eb, arc->value(at))[0];
                    const auto x = blend_detail::crossing(*arc, *eb.curve, at, u0, T(10) * tol);
                    if (x && (*x)[0] >= lo && (*x)[0] <= hi)
                        at = (*x)[0];
                }
                best = fillet_detail::edge_point(eb, arc->value(at))[1];
                if (!(best <= T(10) * tol) || !(at > cuts.back()) || !(at < th))
                    blend_detail::refuse<T>(op,
                                            std::format("the circle where the last ball touches a rounded end in several faces does not cross the edge between two of them "
                                                        "in turn (the end faces end higher or lower than the ball there, or the circle is {:.3g} off it); ",
                                                        best) +
                                                fillet_instead,
                                            with(between));
                cuts.push_back(at);
            }
            cuts.push_back(th);
            constexpr int na = 10;
            T turn{};
            std::vector<std::array<std::array<T, 3>, na + 1>> ys(ends.size());
            std::vector<T> devs(ends.size());
            for (std::size_t f = 0; f < ends.size(); ++f)
            {
                const auto &srf = *m.face(ends[f]).surface;
                for (int i = 0; i <= na; ++i)
                {
                    const auto X = arc->value(i == na ? cuts[f + 1] : cuts[f] + (cuts[f + 1] - cuts[f]) * T(i) / T(na));
                    ys[f][std::size_t(i)] = extrema_surf_pnt(srf, X, tol / T(100), std::array<std::size_t, 2>{10, 10});
                    const auto &y = ys[f][std::size_t(i)];
                    devs[f] = std::max(devs[f], y[2]);
                    turn = std::max(turn, norm(cross(normal_direction(srf, y[0], y[1]), unit(X - C))));
                }
                cap.deviation = std::max(cap.deviation, devs[f]);
            }
            // (measuring only, a nearly tangent end: what it would need, the arc inside E still)
            if (measure)
                *measure = CapMeasure<T>{std::max(d2, cap.deviation), turn, r};
            if (!measure && !(cap.deviation <= tol))
                blend_detail::refuse<T>(op,
                                        std::format("a rounded end the last ball does not touch along a circle: the circle is up to {:.3g} off the end face, "
                                                    "over tol = {:.3g}; ",
                                                    cap.deviation, tol) +
                                            advice("tol", cap.deviation, cap.deviation <= nearly_tangent<T> * r),
                                        involved);
            if (!measure && !(turn <= o.angular_tol))
                blend_detail::refuse<T>(op,
                                        std::format("a rounded end the last ball does not touch along a circle: the end face turns from the ball by a sine up "
                                                    "to {:.3g}, over angular_tol = {:.3g}; ",
                                                    turn, o.angular_tol) +
                                            advice("angular_tol", turn, turn <= nearly_tangent<T>),
                                        involved);
            for (std::size_t f = 0; f < ends.size(); ++f)
                for (int i = 1; i < na; ++i)
                    if (classify(m, ends[f], point<T, 2>{ys[f][std::size_t(i)][0], ys[f][std::size_t(i)][1]}, tol) == Location::Out)
                        blend_detail::refuse<T>(op,
                                                "the circle where the last ball touches the end face leaves it (the end face ends higher or lower than the "
                                                "ball there); fillet the edges of the middle face instead, at a radius under half its width",
                                                involved);
            if (measure)
                return cap;
            cap.arc = arc;
            for (std::size_t f = 0; f < ends.size(); ++f)
            {
                BlendCapPiece<T> pc;
                pc.face = ends[f];
                pc.arc = ends.size() == 1 ? arc : std::make_shared<EllipseCurve<T>>(arc->radius1(), arc->radius2(), arc->frame(), cuts[f], cuts[f + 1]);
                const auto &srf = *m.face(ends[f]).surface;
                Edge<T> tmp;
                tmp.curve = pc.arc;
                tmp.u1 = cuts[f], tmp.u2 = cuts[f + 1];
                MakeFaceOptions<T> mo;
                // (the circle may be off E within tol: a rounded end tangent within angular_tol only;
                // the edge as loose as that, `cap.deviation`)
                mo.pcurve_tol = std::max(tol / T(10), T(2) * devs[f]);
                mo.n_samples_max = 8193;
                const auto fit = project_pcurve(tmp, srf, surface_closure(srf, tol), std::optional<point<T, 2>>{}, mo);
                if (!fit)
                    blend_detail::refuse<T>(op, "the circle where the last ball touches the end face has no pcurve on it within the tolerance", involved);
                pc.on_face = fit->pcurve;
                pc.deviation = std::max(devs[f], fit->deviation);
                cap.deviation = std::max(cap.deviation, pc.deviation);
                cap.pieces.push_back(std::move(pc));
            }
            cap.on_face = cap.pieces.front().on_face;
            // the sphere, framed as the lunes: x toward the middle of both arcs, z across P1 P2;
            // its poles and its seam off the cap (ahead of the plane of the section, on the side
            // of M of the plane of the circle)
            const auto sec = fillet_detail::circle3(P1, PM, P2);
            if (!sec)
                blend_detail::refuse<T>(op, "the contacts of the last ball of a rounded end are aligned", involved);
            const auto Os = std::get<0>(*sec);
            auto ns = std::get<1>(*sec);
            if (ns * out < T(0))
                ns = T(-1) * ns;
            const auto towards_m = (PM - O) * nc >= T(0) ? nc : T(-1) * nc;
            auto in_cap = [&](const point<T, 3> &X) {
                return (X - Os) * ns > T(-1e-3) * r && (X - O) * towards_m > T(-1e-3) * r;
            };
            const auto xs = unit((PM + arc->value(th / T(2))) / T(2) - C), zs = unit(cross(xs, P2 - P1));
            bool clear = !in_cap(C + r * zs) && !in_cap(C - r * zs);
            for (int i = -4; i <= 4 && clear; ++i)
            {
                const T v = pi / T(2) * T(i) / T(5);
                clear = !in_cap(C + r * (-std::cos(v) * xs + std::sin(v) * zs));
            }
            if (!clear)
                blend_detail::refuse<T>(op, "the sphere of a rounded end cannot be framed clear of its poles (not handled)", involved);
            cap.sphere = std::make_shared<SphericalSurface<T>>(r, ax2<T, 3>{C, zs, xs}, std::array<T, 4>{-pi, pi, -pi / T(2), pi / T(2)});
            return cap;
        }

        /**
         * A piece of a chain of guides (PR 7 of stage 8, sets of faces): the range [ta, tb] of
         * the parameter of its guide edge where the three faces of its setup hold the contacts;
         * `chain_end`: whether the end at ta, at tb, is an end of the chain (an end of the middle
         * faces: an end face, a free end or a rounded end there), not a joint with the next piece.
         * `march_only`: the stations only, given to `inspect` (where the contacts leave their faces).
         */
        template <std::floating_point T>
        struct Range
        {
            T ta{}, tb{};
            std::array<bool, 2> chain_end{};
            bool march_only{};
            std::array<std::size_t, 2> which{}; ///< at a chain end: which (0, its start; 1, its end)
        };

        /// The ball at t of a march, and the range [a, b] it was marched over (`geometry`, `Range::march_only`).
        template <std::floating_point T>
        using Inspect = std::function<void(const std::function<Ball<T>(T)> &, T, T)>;

        /**
         * The geometry of the full round of the setup q (file header): an `EdgeBlend` on the
         * parameter of the guide, its contacts on F1 and F2, its spine the centres of the balls.
         * `move`: where given, two closed sides whose seams the contacts cross at different
         * stations are not refused: the seam of one is to be moved (`SeamMove`), its contact given
         * on its surface over the moved parameters; without it (`full_round_geometry`), refused.
         */
        template <std::floating_point T>
        auto geometry(const Model<T> &m, const Setup<T> &q, const FilletOptions<T> &o, const std::string &op, SeamMove<T> *move = nullptr,
                      std::array<std::optional<CapMeasure<T>>, 2> *nears = nullptr, const Range<T> *piece = nullptr, const std::type_identity_t<Inspect<T>> &inspect = {})
            -> EdgeBlend<T>
        {
            if (move)
                *move = SeamMove<T>{};
            using fillet_detail::unit;
            const EdgeId eid = q.guide[0];
            const auto &ed = m.edge(eid), &ed2 = m.edge(q.guide[1]);
            // (the range of the guide marched: the edge, or a piece of a chain, PR 7)
            const T u1 = piece ? piece->ta : ed.u1, u2 = piece ? piece->tb : ed.u2;
            const T tol = o.tol;
            const T sgn = q.convex ? T(-1) : T(1);
            std::array<T, 3> sign{};
            for (std::size_t k = 0; k < 3; ++k)
                sign[k] = sgn * (q.side[k].orient == Orientation::Forward ? T(1) : T(-1));
            auto no_ball = [&] [[noreturn]] () {
                blend_detail::refuse<T>(op,
                                        "no ball touches the three faces at a station of the middle face (sides that part from it, or a middle face too wide "
                                        "for them): " + std::string(fillet_edges_instead),
                                        {q.f[1]});
            };

            // ---- the circle inscribed in the tangents of the three faces in the plane across
            // the guide at t (within the edge): the start of the first station
            auto seed = [&](T t, const std::array<const Surface<T, 3> *, 3> &srf) -> std::array<T, 10> {
                t = std::clamp(t, ed.u1, ed.u2);
                const auto p = ed.curve->value(t);
                const auto te = unit(ed.curve->value(t, 1));
                // the point of the other edge in that plane: of its crossings of the plane (bracketed
                // between 256 points, then bisected), the nearest; none, its nearest point. (A Newton
                // from the nearest of a few points could leave for the far side of a loop, PR 4, code
                // review I-1: a square tube, its guide the outer edge)
                auto h_of = [&](T u) { return (ed2.curve->value(u) - p) * te; };
                constexpr int n2 = 256;
                T t2 = ed2.u1, gap = std::numeric_limits<T>::infinity();
                for (int i = 0; i <= n2; ++i)
                {
                    const T u = ed2.u1 + (ed2.u2 - ed2.u1) * T(i) / T(n2);
                    if (const T d = norm(ed2.curve->value(u) - p); d < gap)
                        gap = d, t2 = u;
                }
                gap = std::numeric_limits<T>::infinity();
                // (a point of the other edge on the plane within rounding, its vertex there: a
                // crossing, which the signs either side could miss; seams apart put the middle of the
                // guide across the vertex of the other edge, PR 5)
                const T hz = T(1e-12) * (T(1) + norm(p));
                for (int i = 0; i <= n2; ++i)
                {
                    const T u = ed2.u1 + (ed2.u2 - ed2.u1) * T(i) / T(n2);
                    if (std::abs(h_of(u)) <= hz)
                        if (const T dd = norm(ed2.curve->value(u) - p); dd < gap)
                            gap = dd, t2 = u;
                }
                for (int i = 0; i < n2; ++i)
                {
                    T u0 = ed2.u1 + (ed2.u2 - ed2.u1) * T(i) / T(n2), u1 = ed2.u1 + (ed2.u2 - ed2.u1) * T(i + 1) / T(n2);
                    T h0 = h_of(u0);
                    const T h1 = h_of(u1);
                    if (h0 * h1 > T(0))
                        continue;
                    for (int j = 0; j < 60 && h0 != T(0); ++j)
                    {
                        const T um = (u0 + u1) / T(2), hm = h_of(um);
                        if (h0 * hm <= T(0))
                            u1 = um;
                        else
                            u0 = um, h0 = hm;
                    }
                    const T u = h0 == T(0) ? u0 : (u0 + u1) / T(2);
                    if (const T d = norm(ed2.curve->value(u) - p); d < gap)
                        gap = d, t2 = u;
                }
                const auto pq = ed2.curve->value(t2) - p;
                auto d = pq - (pq * te) * te;
                const T w = norm(d);
                if (!(w > tol))
                    no_ball();
                d = d / w;
                const auto b1 = away(q.side[0], t, te), b2 = away(q.side[2], t2, te);
                const T t1h = std::tan(std::acos(std::clamp(d * b1, T(-1), T(1))) / T(2)), t2h = std::tan(std::acos(std::clamp(T(-1) * (d * b2), T(-1), T(1))) / T(2));
                const T x = w * t2h / (t1h + t2h), r = w * t1h * t2h / (t1h + t2h);
                // (the centre on the side of M where the sides go)
                auto nin = b1 - (b1 * d) * d;
                if (!(norm(nin) > T(1e-9)) || !(r > tol) || !std::isfinite(r))
                    no_ball();
                nin = unit(nin);
                const auto c = p + x * d + r * nin;
                const auto uv1 = moved(*srf[0], q.side[0].pcurve->value(t), x * b1);
                const auto uvm = moved(*srf[1], q.side[1].pcurve->value(t), x * d);
                const auto uv2 = moved(*srf[2], q.side[2].pcurve->value(t2), (w - x) * b2);
                return {uv1[0], uv1[1], uvm[0], uvm[1], uv2[0], uv2[1], c[0], c[1], c[2], r};
            };
            // a guide whose tangent turns at a knot (a polyline): no ball rolls round the kink, refused
            // before the march (which, from the inscribed circle, could step over it; code review)
            // (the curve of the guide at u, its derivative of order d: round a loop u taken modulo the
            // period, on an open edge within it; a knot close to an end checked on both sides of it
            // without evaluating past the curve, code review of PR 5)
            auto on_edge = [&](T u, std::size_t d) {
                if (q.closed)
                {
                    const T p = ed.u2 - ed.u1;
                    if (u < ed.u1 || u > ed.u2)
                        u = ed.u1 + std::fmod(std::fmod(u - ed.u1, p) + p, p);
                }
                else
                    u = std::clamp(u, ed.u1, ed.u2);
                return ed.curve->value(u, d);
            };
            std::vector<T> kinks = fillet_detail::edge_weak_knots(*ed.curve, 1);
            // (an edge on a surface, the top of a prism: the knots of its pcurve, and where it
            // crosses the knots of the surface)
            if (const auto *cs = dynamic_cast<const CurveOnSurface<T, 3> *>(ed.curve.get()))
            {
                const auto &pc = *cs->p_basisCurve();
                if (const auto *b2 = dynamic_cast<const BSCurve<T, 2> *>(&pc))
                    std::ranges::copy(fillet_detail::weak_knots(b2->knotsFlats(), b2->degree(), 1), std::back_inserter(kinks));
                else if (const auto *r2 = dynamic_cast<const BSCurveRational<T, 2> *>(&pc))
                    std::ranges::copy(fillet_detail::weak_knots(r2->knotsFlats(), r2->degree(), 1), std::back_inserter(kinks));
                for (std::size_t d = 0; d < 2; ++d)
                    for (const T x : surface_knots_below(*cs->p_basisSurface(), d, 1))
                        std::ranges::copy(fillet_detail::crossings(pc, ed.u1, ed.u2, d, x, fillet_detail::view_periods(*cs->p_basisSurface())[d]), std::back_inserter(kinks));
            }
            for (const T k : kinks)
            {
                if (!(k > u1 && k < u2))
                    continue;
                const T h = T(1e-9) * (ed.u2 - ed.u1);
                const auto d0 = unit(on_edge(k - h, 1)), d1 = unit(on_edge(k + h, 1));
                if (const T turn = std::atan2(norm(cross(d0, d1)), d0 * d1); turn > o.angular_tol)
                    blend_detail::refuse<T>(op,
                                            std::string("no ball touches the three faces where the guide kinks (its tangent turns by ") +
                                                std::to_string(turn * T(180) / std::numbers::pi_v<T>) +
                                                " degrees at a knot of its curve): the guide kinks; round its kink first (fillet the edges of the sides there), or "
                                                "split the middle face at the kink",
                                            {q.f[1]});
            }
            const T tm = (u1 + u2) / T(2);
            const auto x0 = seed(tm, {q.side[0].surface.get(), q.side[1].surface.get(), q.side[2].surface.get()});
            const T r0 = x0[9];
            // (its point on the middle within the bounds of its surface: a middle face narrower than
            // the step of its contact, a piece of a chain, code review of PR 7)
            const T width = [&] {
                const auto bm = q.side[1].surface->bounds();
                return norm(q.side[1].surface->value(std::clamp(x0[2], bm[0], bm[1]), std::clamp(x0[3], bm[2], bm[3])) - ed.curve->value(tm)) * T(2);
            }();

            // ---- the supports and the guide, continued past the ends of the middle face: by the
            // extension, and as far as the other edge of M runs past the ends of the guide (an
            // oblique end, the guide on its short side)
            T overhang{};
            for (const bool start : {true, false})
            {
                // (a joint of two pieces of a chain: none)
                if (piece && !piece->chain_end[start ? 0 : 1])
                    continue;
                const T u = start ? ed.u1 : ed.u2;
                const auto out = (start ? T(-1) : T(1)) * unit(ed.curve->value(u, 1));
                const VertexId w = (start == q.same) ? ed2.v1 : ed2.v2;
                overhang = std::max(overhang, (m.vertex(w).pnt - ed.curve->value(u)) * out);
                // (an end cut by several faces, PR 7c: as far as a prow goes)
                if (const std::size_t k = start ? 0 : 1; q.end_faces[k].size() > 1 && !q.cap[k])
                    for (auto e : q.ends[k])
                        for (const VertexId x : {m.edge(e).v1, m.edge(e).v2})
                            overhang = std::max(overhang, (m.vertex(x).pnt - ed.curve->value(u)) * out);
            }
            // (a loop: none, no end face to cut)
            const T ext = q.closed ? T(0) : o.extension * r0 + overhang;
            const T reach = T(2) * (r0 + width) + ext;
            std::array<fillet_detail::Support<T>, 3> sup;
            for (std::size_t k = 0; k < 3; ++k)
            {
                sup[k] = fillet_detail::support(m, q.side[k], k == 2 ? ed2 : ed, reach, tol);
                // a face closing across a seam without being periodic (a closed B-spline: the
                // profile of a fin) seen past its seam, as the supports of the fillets of edges
                if (!dynamic_cast<const ElementarySurface<T> *>(sup[k].surface.get()))
                    if (const auto per = fillet_detail::unrepeated(*sup[k].surface, fillet_detail::periods_of(*sup[k].surface, tol), tol); per[0] > T(0) || per[1] > T(0))
                        sup[k].surface = std::make_shared<SeamlessSurface<T>>(sup[k].surface, per);
            }
            T lo{}, hi{};
            std::shared_ptr<Curve<T, 3>> guide = fillet_detail::continued_edge(ed, ext, std::array<fillet_detail::Side<T>, 2>{q.side[0], q.side[1]}, {sup[0].surface, sup[1].surface}, tol, lo, hi);
            const T v1 = norm(ed.curve->value(u1, 1)), v2 = norm(ed.curve->value(u2, 1));
            T a = std::max(lo, u1 - ext / v1), b = std::min(hi, u2 + ext / v2);

            // ---- the stations
            const T scale = T(1) + norm(ed.curve->value(tm)) + r0;
            auto solve = [&](T t, const std::array<T, 10> &start) -> std::optional<std::array<T, 10>> {
                const auto e = guide->value(t);
                // (round a loop the tangent at its ends too: clamped, it tilts the plane of the
                // station there, its contacts off the seams by 1e-9, PR 5)
                const auto te = q.closed ? unit(on_edge(t, 1)) : unit(guide->value(std::clamp(t, lo + T(1e-9) * (hi - lo), hi - T(1e-9) * (hi - lo)), 1));
                thick_detail::Vec<T> x(10);
                for (int i = 0; i < 10; ++i)
                    x[i] = start[std::size_t(i)];
                const T res = thick_detail::gauss_newton<T>(x, [&](const thick_detail::Vec<T> &y, thick_detail::Vec<T> &f, thick_detail::Mat<T> &J) {
                    f.resize(10);
                    J = thick_detail::Mat<T>::Zero(10, 10);
                    const point<T, 3> c{y[6], y[7], y[8]};
                    const T r = y[9];
                    for (int k = 0; k < 3; ++k)
                    {
                        const auto &srf = sup[std::size_t(k)].surface;
                        const T sg = sign[std::size_t(k)];
                        const OffsetSurface<T> off{srf, sg * r};
                        std::array<point<T, 3>, 4> D;
                        // (derivatives: [0] value, [1] d/dv, [2] d/du, [3] d2/dudv)
                        off.derivatives(y[2 * k], y[2 * k + 1], 1, 1, D.data());
                        const auto N = normal_direction(*srf, y[2 * k], y[2 * k + 1]);
                        for (int i = 0; i < 3; ++i)
                        {
                            const auto row = 3 * k + i;
                            f[row] = D[0][std::size_t(i)] - c[std::size_t(i)];
                            J(row, 2 * k) = D[2][std::size_t(i)];
                            J(row, 2 * k + 1) = D[1][std::size_t(i)];
                            J(row, 6 + i) = T(-1);
                            J(row, 9) = sg * N[std::size_t(i)];
                        }
                    }
                    f[9] = (c - e) * te;
                    for (int i = 0; i < 3; ++i)
                        J(9, 6 + i) = te[std::size_t(i)];
                });
                if (!(res <= T(1e-12) * scale) || !(x[9] > tol))
                    return std::nullopt;
                std::array<T, 10> r;
                for (int i = 0; i < 10; ++i)
                    r[std::size_t(i)] = x[i];
                return r;
            };
            auto ball_of = [&](const std::array<T, 10> &x) {
                Ball<T> bl;
                bl.c = {x[6], x[7], x[8]};
                bl.r = x[9];
                for (std::size_t k = 0; k < 3; ++k)
                {
                    bl.uv[k] = {x[2 * k], x[2 * k + 1]};
                    bl.p[k] = sup[k].surface->value(x[2 * k], x[2 * k + 1]);
                }
                return bl;
            };
            // a station from one solved, the step halved where Gauss-Newton fails or the ball jumps
            // to another root (its contacts moved further than the guide carries them: 4 times its
            // speed, on the step divided, not growing with the step; past a thin nose the plane of
            // the station meets M again, and a ball tangent to the three faces there is a solution
            // too, PR 4, § 3.5)
            std::map<T, std::array<T, 10>> solved;
            // (what the guide carries each contact by: its own move, and its turn times the distance
            // of the contact from it; the contact across the inner corner of a tight bend moves much
            // faster than the guide, PR 4, code review I-1)
            auto jumped = [&](const std::array<T, 10> &x0, T t0, const std::array<T, 10> &x1, T t1) {
                const auto b0 = ball_of(x0), b1 = ball_of(x1);
                const auto g0 = guide->value(t0), g1 = guide->value(t1);
                const auto d0 = unit(guide->value(t0, 1)), d1 = unit(guide->value(t1, 1));
                const T turn = std::atan2(norm(cross(d0, d1)), d0 * d1);
                for (std::size_t k = 0; k < 3; ++k)
                    if (norm(b1.p[k] - b0.p[k]) > T(4) * (norm(g1 - g0) + turn * norm(b0.p[k] - g0)) + T(10) * tol)
                        return true;
                return false;
            };
            auto advance = [&](auto &&self, T t0, T t1, int depth) -> bool {
                const auto &x0 = solved.at(t0);
                auto x = solve(t1, x0);
                // (Gauss-Newton failing from the station before, not a jump: again from the circle
                // inscribed in the tangents there, as PR 3, under the same guard. Where the speed of
                // the parameter of a side jumps (a line joined to an arc parametrized by its angle,
                // the faces extruded from it), the station before is no start; code review)
                if (!x && t1 >= ed.u1 && t1 <= ed.u2)
                    x = solve(t1, seed(t1, {sup[0].surface.get(), sup[1].surface.get(), sup[2].surface.get()}));
                if (x && !jumped(x0, t0, *x, t1))
                {
                    solved.insert_or_assign(t1, *x);
                    return true;
                }
                if (depth == 0)
                    return false;
                const T mid = (t0 + t1) / T(2);
                return self(self, t0, mid, depth - 1) && self(self, mid, t1, depth - 1);
            };
            // (the march stopped, no ball: first the folding of a face at the radius of the first
            // ball, which leaves no ball where it folds (the fin thicker than the nose of its edge
            // is round, question 18 (b)); otherwise no ball)
            const char *face_names[3] = {"the first side", "the middle face", "the second side"};
            // (around the station t that failed, from the nearest one solved: its radius, and within
            // 4 of them plus the step of the guide)
            auto stopped = [&] [[noreturn]] (T t) {
                if (!solved.empty())
                {
                    auto it = solved.lower_bound(t);
                    if (it == solved.end() || (it != solved.begin() && t - std::prev(it)->first < it->first - t))
                        --it;
                    const T r = it->second[9];
                    const auto p = guide->value(t);
                    const T reach = T(4) * r + norm(p - guide->value(it->first));
                    if (const auto f = fold_near(m, q, sign, p, reach, r))
                        blend_detail::refuse<T>(op,
                                                std::string("the radius of the full round (") + std::to_string(r) + ") exceeds a radius of curvature of " +
                                                    face_names[f->first] + " along the guide (" + std::to_string(f->second) +
                                                    "): its centre line would fold back",
                                                {q.f[f->first]});
                }
                no_ball();
            };
            // (a station asked by the skin or a check: from the nearest station of the march)
            auto find = [&](T t) -> const std::array<T, 10> * {
                if (const auto it = solved.find(t); it != solved.end())
                    return &it->second;
                if (solved.empty())
                    return nullptr;
                auto it = solved.lower_bound(t);
                if (it == solved.end() || (it != solved.begin() && t - std::prev(it)->first < it->first - t))
                    --it;
                if (!advance(advance, it->first, t, 8))
                    return nullptr;
                return &solved.at(t);
            };
            auto raw = [&](T t) -> const std::array<T, 10> & {
                const auto *x = find(t);
                if (!x)
                    stopped(t); // (the folding of a face first, as where the march stops)
                return *x;
            };
            // the march of `fillet_law` (stage 5): 512 steps over the edge from its middle, each
            // divided down to 1/1024 where it must; then past the vertices of the guide as far as
            // there is a ball (a middle face narrowing toward its end: none past the point where
            // its sides meet): the blend ends at the last station solved. A loop: round it, its
            // stations at both ends the same
            {
                const auto x = solve(tm, seed(tm, {sup[0].surface.get(), sup[1].surface.get(), sup[2].surface.get()}));
                if (!x)
                    no_ball();
                solved.emplace(tm, *x);
            }
            constexpr int nm = 256;
            for (const bool up : {true, false})
            {
                const T end = up ? u2 : u1, limit = up ? b : a;
                T prev = tm;
                for (int i = 1; i <= nm; ++i)
                {
                    const T t = i == nm ? end : tm + (end - tm) * T(i) / T(nm);
                    if (!advance(advance, prev, t, 10))
                        stopped(t);
                    prev = t;
                }
                T last = end;
                for (int i = 1; i <= 32 && limit != end; ++i)
                {
                    const T t = i == 32 ? limit : end + (limit - end) * T(i) / T(32);
                    if (!advance(advance, last, t, 6))
                        break;
                    last = t;
                }
                (up ? b : a) = last;
            }
            if (q.closed)
            {
                const auto b0 = ball_of(solved.at(a)), b1 = ball_of(solved.at(b));
                T gap = norm(b1.c - b0.c);
                for (std::size_t k = 0; k < 3; ++k)
                    gap = std::max(gap, norm(b1.p[k] - b0.p[k]));
                if (!(gap <= T(10) * tol))
                    blend_detail::refuse<T>(op, "the full round round a loop does not close (its balls at the start and at the end of the loop differ)", {q.f[1]});
                // a side closing across a seam without being periodic (a closed B-spline): the loop from
                // where its contact crosses the seam (question 14), as `fillet_law`, the contact then
                // within the bounds of the face. Every side closing across a seam (periodic too) has a
                // seam edge there that its contact must meet at a vertex of the loop: two sides whose
                // contacts cross their seams at different stations are refused (the loop starts at one
                // station; code review I-3)
                const T period = b - a;
                std::optional<T> start;
                bool movable = false; // (the start set by a closed B-spline side)
                // (each crossing: the side, its direction, the station, whether a closed B-spline)
                struct Crossing
                {
                    std::size_t k, d;
                    T t;
                    bool bspline;
                };
                std::vector<Crossing> crossings;
                for (std::size_t k : {std::size_t{0}, std::size_t{2}})
                {
                    const auto *sv = dynamic_cast<const SeamlessSurface<T> *>(sup[k].surface.get());
                    const auto per = fillet_detail::periods_of(*sup[k].surface, tol);
                    for (std::size_t d = 0; d < 2; ++d)
                    {
                        if (!(per[d] > T(0)))
                            continue;
                        const T seam = sup[k].surface->bounds()[2 * d];
                        auto g = [&](T u) {
                            const T y = ball_of(raw(u)).uv[k][d] - seam;
                            return y - per[d] * std::round(y / per[d]);
                        };
                        // the crossing: a sign change of g between stations, or a station on the seam
                        std::optional<T> cross;
                        if (std::abs(g(a)) <= T(1e-9) * per[d])
                            cross = a;
                        constexpr int nseam = 256;
                        for (int i = 0; i < nseam && !cross; ++i)
                        {
                            T lo2 = a + period * T(i) / T(nseam), hi2 = a + period * T(i + 1) / T(nseam);
                            T glo = g(lo2);
                            const T ghi = g(hi2);
                            if (glo == T(0))
                            {
                                cross = lo2;
                                break;
                            }
                            if (!(glo * ghi < T(0)) || std::abs(ghi - glo) > per[d] / T(2))
                                continue;
                            for (int j = 0; j < 80 && hi2 - lo2 > T(1e-15) * (T(1) + std::abs(lo2)); ++j)
                            {
                                const T mid = (lo2 + hi2) / T(2), gm = g(mid);
                                if (gm * glo > T(0))
                                    lo2 = mid, glo = gm;
                                else
                                    hi2 = mid;
                            }
                            cross = (lo2 + hi2) / T(2);
                        }
                        if (!cross)
                            continue;
                        // (at either end of the loop: its start)
                        if (!(*cross > a + T(1e-9) * period && *cross < b - T(1e-9) * period))
                            cross = a;
                        crossings.push_back({k, d, *cross, sv != nullptr});
                    }
                }
                // one station for all, or the seam of one side moved (PR 5): the loop from the
                // crossing of F1 (at the vertex of the guide, for a side made by an extrusion or a
                // revolution), the seam of F2 moved to where its contact is there; the other way
                // when F1 does not close
                // (apart: at stations whose contacts on a side are farther than tol from each other;
                // closer, the seams are aligned within tol, the path of aligned seams)
                const bool apart = std::ranges::any_of(crossings, [&](const Crossing &c) {
                    if (!(std::abs(c.t - crossings.front().t) > T(1e-9) * period))
                        return false;
                    const auto b0 = ball_of(raw(c.t)), b1 = ball_of(raw(crossings.front().t));
                    return norm(b1.p[c.k] - b0.p[c.k]) > tol || norm(b1.p[crossings.front().k] - b0.p[crossings.front().k]) > tol;
                });
                if (apart)
                {
                    const auto keep = std::ranges::find_if(crossings, [](const Crossing &c) { return c.k == 0; });
                    const auto moved = std::ranges::find_if(crossings, [](const Crossing &c) { return c.k == 2; });
                    const bool one_each = crossings.size() == 2 && keep != crossings.end() && moved != crossings.end();
                    if (!move || !one_each)
                        blend_detail::refuse<T>(op,
                                                "the sides close across seams that the contacts cross at different stations of the loop: not handled "
                                                "(the loop has one vertex, where it starts; align the seams of the sides)",
                                                {q.f[0], q.f[2]});
                    start = keep->t;
                    movable = true;
                    const auto per = fillet_detail::periods_of(*sup[2].surface, tol);
                    const T seam = sup[2].surface->bounds()[2 * moved->d];
                    const auto b2 = ball_of(raw(keep->t));
                    T u0 = b2.uv[2][moved->d];
                    u0 = seam + std::fmod(std::fmod(u0 - seam, per[moved->d]) + per[moved->d], per[moved->d]);
                    // (a knot of F2, or its seam, within 1e-8 of a period and tol / 2 in space: the
                    // seam put on it; just past it, the moved surface would keep a span of that
                    // length at its end, where the march stalls and the contact runs off; code
                    // review of PR 5)
                    {
                        auto ks = surface_knots_below(*sup[2].surface, moved->d, std::size_t{1000});
                        ks.push_back(seam), ks.push_back(seam + per[moved->d]);
                        T best = u0, gap = std::numeric_limits<T>::infinity();
                        for (const T k : ks)
                            if (const T dk = std::abs(k - u0); dk < gap && dk <= T(1e-8) * per[moved->d])
                            {
                                auto at = b2.uv[2];
                                at[moved->d] = k;
                                if (norm(sup[2].surface->value(at[0], at[1]) - b2.p[2]) <= tol / T(2))
                                    gap = dk, best = k;
                            }
                        u0 = best >= seam + per[moved->d] ? seam : best;
                    }
                    *move = SeamMove<T>{true, 2, moved->d, u0, per[moved->d]};
                }
                else if (!crossings.empty())
                {
                    start = crossings.front().t;
                    movable = std::ranges::any_of(crossings, [](const Crossing &c) { return c.bspline; });
                }
                // (a periodic side alone keeps the start at the vertex of the guide: its contact
                // crosses its seam there, or the refusal above)
                if (!movable)
                    start.reset();
                if (start && *start != a)
                {
                    const T t0 = *start;
                    a = t0, b = t0 + period, lo = a, hi = b;
                    guide = std::make_shared<fillet_detail::LoopCurve<T>>(ed.curve, ed.u1, ed.u2, a, b);
                    std::map<T, std::array<T, 10>> shifted;
                    for (const auto &[t, x] : solved)
                        shifted.insert_or_assign(t < a ? t + period : t, x);
                    solved = std::move(shifted);
                }
            }
            // (a piece of a chain: its stations shown before any check, where the faces holding the
            // contacts are found, PR 7)
            if (inspect)
                inspect([&](T t) { return ball_of(raw(t)); }, a, b);
            if (piece && piece->march_only)
            {
                EdgeBlend<T> rb;
                rb.edge = eid, rb.a = a, rb.b = b, rb.t1 = u1, rb.t2 = u2;
                return rb;
            }
            constexpr int ns = 64;
            auto at = [&](int i) { return i == 0 ? a : i == ns ? b : a + (b - a) * T(i) / T(ns); };
            // the balls nest where the radius varies faster than the centre moves: no envelope there
            for (int i = 0; i < ns; ++i)
            {
                const auto b0 = ball_of(raw(at(i))), b1 = ball_of(raw(at(i + 1)));
                if (!(std::abs(b1.r - b0.r) < norm(b1.c - b0.c) * (T(1) - T(1e-6))))
                    blend_detail::refuse<T>(op,
                                            "the balls of the full round nest (the middle face narrows or widens faster than the ball moves along it): " +
                                                std::string(fillet_edges_instead),
                                            {q.f[1]});
            }
            auto station = [&](T t) {
                const auto bl = ball_of(raw(t));
                // the characteristic circle: through the three contacts
                const auto circle = fillet_detail::circle3(bl.p[0], bl.p[1], bl.p[2]);
                if (!circle)
                    blend_detail::refuse<T>(op, "the contacts of a ball of the full round are aligned", {q.f[1]});
                fillet_detail::Station<T> st;
                st.c = bl.c;
                st.p1 = bl.p[0], st.p2 = bl.p[2];
                st.uv1 = bl.uv[0], st.uv2 = bl.uv[2];
                st.m = std::get<0>(*circle);
                st.via = bl.p[1];
                return st;
            };

            EdgeBlend<T> rb;
            rb.edge = eid;
            rb.convex = q.convex;
            rb.a = a, rb.b = b;
            rb.t1 = q.closed ? a : u1, rb.t2 = q.closed ? b : u2;
            rb.closed = q.closed;
            rb.circular = true;
            rb.contacts[0].face = q.f[0], rb.contacts[1].face = q.f[2];
            rb.contacts[0].support = sup[0].surface, rb.contacts[1].support = sup[2].surface;

            // ---- folding, which `check` does not see (question 18), at the contacts of 65
            // stations: (a) across, a face more curved toward the ball than the ball along the arc
            // of the section (the arc leaves the face); (b) along, a face more curved toward the
            // ball than the ball along the contact (the centre line folds back, the surface cuts
            // itself; the offset of `fillet_law` folds there). The normal curvatures at the
            // contacts, not the offset of the whole face: a U whose walls are the sides folds at its
            // bottom, far from the fillet
            {
                const auto &names = face_names;
                // (the larger principal curvature toward the ball, at the 129 stations where the
                // surface is checked: a face more curved obliquely than across and along too;
                // across or along by its direction, PR 4, code review m-2)
                for (int i = 0; i <= 2 * ns; ++i)
                {
                    const T t = a + (b - a) * T(i) / T(2 * ns);
                    const auto bl = ball_of(raw(t));
                    const T h = (b - a) / T(4 * ns);
                    const auto prev = ball_of(raw(std::max(a, t - h))), next = ball_of(raw(std::min(b, t + h)));
                    const auto circle = fillet_detail::circle3(bl.p[0], bl.p[1], bl.p[2]);
                    for (std::size_t k = 0; k < 3; ++k)
                    {
                        const auto toward = unit(bl.c - bl.p[k]);
                        const auto [kappa, dir] = most_bending(*sup[k].surface, bl.uv[k], toward);
                        if (!(kappa > (T(1) + T(1e-6)) / bl.r))
                            continue;
                        // across: along the arc of the section; along: along the contact
                        point<T, 3> across{}, along = next.p[k] - prev.p[k];
                        if (circle)
                            across = cross(std::get<1>(*circle), bl.p[k] - std::get<0>(*circle));
                        const T ca = norm(across) > T(0) ? std::abs(dir * unit(across)) : T(0), cl = norm(along) > T(0) ? std::abs(dir * unit(along)) : T(0);
                        if (ca >= cl)
                            blend_detail::refuse<T>(op,
                                                    std::string("the ball of the full round is less curved than ") + names[k] + " across, at its contact (radius of "
                                                        "curvature " + std::to_string(T(1) / kappa) + " along the arc of the section, the ball " + std::to_string(bl.r) +
                                                        "): the arc would leave the face",
                                                    {q.f[k]});
                        blend_detail::refuse<T>(op,
                                                std::string("the radius of the full round (") + std::to_string(bl.r) + ") exceeds a radius of curvature of " + names[k] +
                                                    " along the guide (" + std::to_string(T(1) / kappa) + "): its centre line would fold back",
                                                {q.f[k]});
                    }
                }
            }

            // ---- an exact surface from the stations (§ 3.7 of the stage): the centres on a line or
            // on a circle, the radius constant or linear along the line: a cylinder, a cone, a
            // torus, whatever the faces; kept if, at the stations and between them, the exact arcs
            // lie on it and its normal is that of the envelope, and the contacts drawn on it lie on
            // their faces. The pcurves of the contacts on their faces by interpolation of the
            // stations (projected: the parameters of the contacts solved), the centre line too
            // the knots of the guide, read on the curve of its edge (a loop started at the seam of a
            // side reads the edge past its vertex, `LoopCurve`, which has no knots of its own: the
            // groove of a shaft, its walls swapped, lost its torus to a skin) and brought into
            // [a, b] by periods round a loop
            const T loop_period = ed.u2 - ed.u1;
            auto to_guide = [&](T k) {
                if (!q.closed)
                    return k;
                return k + loop_period * std::ceil((a - k) / loop_period - T(1e-12));
            };
            // (where the curve of the edge is below C^c)
            auto guide_knots = [&](std::size_t c) {
                std::vector<T> r;
                for (const T k : fillet_detail::edge_weak_knots(*ed.curve, c))
                    r.push_back(to_guide(k));
                return r;
            };
            // (an edge on a surface, the edge of a revolution: where its pcurve crosses the knots
            // `xs(surface, d)` of the surface; the parameter on the guide, the point on the
            // surface, the direction and the knot)
            struct Crossing
            {
                T t;
                point<T, 2> uv;
                std::size_t d;
                T x;
            };
            auto guide_crossings = [&](auto &&xs) {
                std::vector<Crossing> r;
                if (const auto *cs = dynamic_cast<const CurveOnSurface<T, 3> *>(ed.curve.get()))
                    for (std::size_t d = 0; d < 2; ++d)
                        for (const T x : xs(*cs->p_basisSurface(), d))
                            for (const T t : fillet_detail::crossings(*cs->p_basisCurve(), ed.u1, ed.u2, d, x, fillet_detail::view_periods(*cs->p_basisSurface())[d]))
                                r.push_back({to_guide(t), cs->p_basisCurve()->value(t), d, x});
                return r;
            };
            // (where the speed of a parameter, or its rate along the curve, jumps across a knot:
            // the joints of the arcs of a rational circle, its rate jumping by 2.3 times the speed
            // over the period; not a knot of a Hermite interpolation of the same circle through
            // many points, 3e-6 there, whose knots would cut in hundreds of pieces to join)
            // (d1, d2: the first and second derivatives on either side of the knot; span: the range
            // of the parameter)
            auto speed_jumps = [](const std::array<point<T, 3>, 2> &d1, const std::array<point<T, 3>, 2> &d2, T span) {
                const T s0 = norm(d1[0]), s1 = norm(d1[1]);
                const T a0 = d2[0] * d1[0] / s0, a1 = d2[1] * d1[1] / s1;
                return std::abs(s1 - s0) > T(1e-9) * (s0 + s1) || std::abs(a1 - a0) * span > T(1e-3) * (s0 + s1);
            };
            auto curve_speed_jumps = [&](T t) {
                const T h = T(1e-9) * loop_period;
                auto at = [&](T u, std::size_t d) { return q.closed ? on_edge(u, d) : guide->value(std::clamp(u, lo, hi), d); };
                return speed_jumps({at(t - h, 1), at(t + h, 1)}, {at(t - h, 2), at(t + h, 2)}, loop_period);
            };
            auto surface_speed_jumps = [&](const Surface<T, 3> &sf, point<T, 2> uv, std::size_t d, T x) {
                const auto bd = sf.bounds();
                const T span = bd[2 * d + 1] - bd[2 * d], h = T(1e-9) * span;
                // (a knot on a bound, the seam of a face moved there (PR 5): across it modulo the
                // period of a closed face, on one side of it otherwise)
                const T per = fillet_detail::periods_of(sf, tol)[d];
                std::array<point<T, 3>, 2> d1, d2;
                for (int side = 0; side < 2; ++side)
                {
                    T y = x + (side == 0 ? -h : h);
                    if (per > T(0) && y > bd[2 * d + 1])
                        y -= per;
                    else if (per > T(0) && y < bd[2 * d])
                        y += per;
                    uv[d] = std::clamp(y, bd[2 * d], bd[2 * d + 1]);
                    d1[std::size_t(side)] = d == 0 ? sf.value(uv[0], uv[1], 1, 0) : sf.value(uv[0], uv[1], 0, 1);
                    d2[std::size_t(side)] = d == 0 ? sf.value(uv[0], uv[1], 2, 0) : sf.value(uv[0], uv[1], 0, 2);
                }
                return speed_jumps(d1, d2, span);
            };
            constexpr int nc = 16;
            std::vector<Ball<T>> balls;
            for (int i = 0; i <= nc; ++i)
                balls.push_back(ball_of(raw(i == nc ? b : a + (b - a) * T(i) / T(nc))));
            const auto &ba = balls.front(), &bb = balls.back();
            const T r_lo = std::ranges::min(balls, {}, &Ball<T>::r).r, r_hi = std::ranges::max(balls, {}, &Ball<T>::r).r;
            const bool constant = r_hi - r_lo <= tol;
            // (the point of a curve f through the stations, its parameters continuous across the periods per)
            // (in pieces between the knots of the guide below C3, joined: the speed of a guide from
            // a revolution, a rational circle, kinks there, the stations no smoother)
            std::vector<T> cuts{a};
            {
                // (below C2: the joints of the arcs of a rational circle, where its speed kinks; not
                // the simple knots of a cubic, C2, which the cubic fit follows, and which a guide
                // interpolated through many points has by hundreds: as many pieces to join)
                std::vector<T> ks;
                for (const T k : guide_knots(2))
                    if (curve_speed_jumps(k))
                        ks.push_back(k);
                // (a curve on a surface, the edge of a revolution: where its pcurve crosses a knot
                // of the surface below C2, the arcs of a rational circle)
                if (const auto *cs = dynamic_cast<const CurveOnSurface<T, 3> *>(ed.curve.get()))
                    for (const auto &x : guide_crossings([](const Surface<T, 3> &sf, std::size_t d) { return surface_knots_below(sf, d, 2); }))
                        if (surface_speed_jumps(*cs->p_basisSurface(), x.uv, x.d, x.x))
                            ks.push_back(x.t);
                // (where a contact crosses a knot of its face below C2, a rational circle joined from
                // arcs: its parameters on the face kink there, the wall of a groove from a revolution
                // with the guide on the bottom, the walls swapped. Below C2 only: a cubic face
                // interpolated through many sections, C2 at its simple knots, would cut at each.
                // The contacts at 65 stations once, then bisection where one crosses)
                {
                    constexpr int nk = 64;
                    std::vector<T> tk;
                    std::vector<std::array<point<T, 2>, 2>> uvk;
                    for (int i = 0; i <= nk; ++i)
                    {
                        tk.push_back(i == nk ? b : a + (b - a) * T(i) / T(nk));
                        const auto bl = ball_of(raw(tk.back()));
                        uvk.push_back({bl.uv[0], bl.uv[2]});
                    }
                    for (std::size_t kk = 0; kk < 2; ++kk)
                    {
                        const std::size_t k = 2 * kk;
                        for (std::size_t d = 0; d < 2; ++d)
                        {
                            const T p = fillet_detail::view_periods(*sup[k].surface)[d];
                            // (and the seam of a closed side, where its parameters may kink too: a
                            // rational circle from one of its joints; crossed within the loop where
                            // the seam of the other side is moved, PR 5)
                            auto xs = surface_knots_below(*sup[k].surface, d, 2);
                            if (p > T(0))
                                xs.push_back(sup[k].surface->bounds()[2 * d]);
                            for (const T x : xs)
                            {
                                auto wrap = [&](T y) { return p > T(0) ? y - p * std::round(y / p) : y; };
                                auto g = [&](T t) { return wrap(ball_of(raw(t)).uv[k][d] - x); };
                                for (int i = 0; i < nk; ++i)
                                {
                                    T tl = tk[std::size_t(i)], th = tk[std::size_t(i + 1)], gl = wrap(uvk[std::size_t(i)][kk][d] - x);
                                    const T gh = wrap(uvk[std::size_t(i + 1)][kk][d] - x);
                                    // (a contact on the knot at a station: there; the stations of a
                                    // revolution fall on its knots)
                                    if (std::abs(gl) <= T(1e-12) * (T(1) + std::abs(x)))
                                    {
                                        if (surface_speed_jumps(*sup[k].surface, ball_of(raw(tl)).uv[k], d, x))
                                            ks.push_back(tl);
                                        continue;
                                    }
                                    if (!(gl * gh < T(0)) || (p > T(0) && std::abs(gh - gl) > p / T(2)))
                                        continue;
                                    for (int j = 0; j < 60 && th - tl > T(1e-13) * (T(1) + std::abs(a) + std::abs(b)); ++j)
                                    {
                                        const T mdl = (tl + th) / T(2), gm = g(mdl);
                                        if (gm * gl > T(0))
                                            tl = mdl, gl = gm;
                                        else
                                            th = mdl;
                                    }
                                    if (const T tc = (tl + th) / T(2); surface_speed_jumps(*sup[k].surface, ball_of(raw(tc)).uv[k], d, x))
                                        ks.push_back(tc);
                                }
                            }
                        }
                    }
                }
                for (const T k : ks)
                    if (k > a + T(1e-9) * (b - a) && k < b - T(1e-9) * (b - a) && std::ranges::none_of(cuts, [&](T c) { return std::abs(c - k) <= T(1e-9) * (b - a); }))
                        cuts.push_back(k);
            }
            std::ranges::sort(cuts);
            cuts.push_back(b);
            auto fit = [&]<std::size_t dim>(auto &&f, const std::array<T, 2> &per, T within) -> std::shared_ptr<BSCurve<T, dim>> {
                std::vector<BSCurve<T, dim>> parts;
                std::optional<point<T, dim>> last;
                for (std::size_t piece = 0; piece + 1 < cuts.size(); ++piece)
                {
                    const T lo = cuts[piece], hi = cuts[piece + 1];
                    std::optional<BSCurve<T, dim>> got;
                    for (std::size_t n = 8; n <= 1024 && !got; n *= 2)
                    {
                        points_vector<T, dim> q;
                        std::vector<T> ts;
                        for (std::size_t i = 0; i <= n; ++i)
                        {
                            const T t = i == n ? hi : lo + (hi - lo) * T(i) / T(n);
                            auto p = f(t);
                            if constexpr (dim == 2)
                            {
                                const auto ref = q.empty() ? last : std::optional<point<T, dim>>{q.back()};
                                if (ref)
                                    for (std::size_t d = 0; d < 2; ++d)
                                        if (per[d] > T(0))
                                            p[d] += per[d] * std::round(((*ref)[d] - p[d]) / per[d]);
                            }
                            q.push_back(p);
                            ts.push_back(t);
                        }
                        BSCurve<T, dim> c = interpolate(q, ts, 3);
                        T dev{};
                        for (std::size_t i = 0; i < n; ++i)
                        {
                            const T t = (ts[i] + ts[i + 1]) / T(2);
                            auto p = f(t);
                            const auto cv = c.value(t);
                            if constexpr (dim == 2)
                                for (std::size_t d = 0; d < 2; ++d)
                                    if (per[d] > T(0))
                                        p[d] += per[d] * std::round((cv[d] - p[d]) / per[d]);
                            dev = std::max(dev, norm(cv - p));
                        }
                        if (dev <= within)
                            got = c;
                    }
                    if (!got)
                        return nullptr;
                    last = got->value(hi);
                    parts.push_back(*got);
                }
                return std::make_shared<BSCurve<T, dim>>(parts.size() == 1 ? parts.front() : fillet_detail::joined(parts));
            };
            // the distance from p to the primitive and its normal there (unit), for the checks
            struct Primitive
            {
                int kind{}; // 1 cylinder, 2 cone, 3 torus
                point<T, 3> o, z;
                T R{}, r{}, alpha{};
            };
            auto measure = [&](const Primitive &pr, const point<T, 3> &p) -> std::pair<T, point<T, 3>> {
                const auto q = p - pr.o;
                const auto along = q * pr.z;
                auto rad = q - along * pr.z;
                const T rr = norm(rad);
                const auto e = rr > T(0) ? rad / rr : point<T, 3>{};
                if (pr.kind == 1)
                    return {std::abs(rr - pr.r), e};
                if (pr.kind == 2)
                {
                    const auto n = std::cos(pr.alpha) * e - std::sin(pr.alpha) * pr.z;
                    return {std::abs(q * n), n};
                }
                const auto ring = pr.o + pr.R * e;
                const auto w = p - ring;
                return {std::abs(norm(w) - pr.r), unit(w)};
            };
            // the line or the circle of the centres
            std::optional<Primitive> prim;
            {
                const auto ca = ba.c, cb = bb.c;
                const auto axis = cb - ca;
                bool on_line = norm(axis) > T(1e-9) * scale;
                for (const auto &x : balls)
                    on_line = on_line && norm(cross(x.c - ca, unit(axis))) <= tol;
                if (on_line && constant)
                    prim = Primitive{1, ca, unit(axis), T(0), (r_lo + r_hi) / T(2), T(0)};
                else if (on_line)
                {
                    // the radius linear along the line: a cone of apex where it vanishes
                    const T ds = norm(axis), dr = bb.r - ba.r, sin_a = std::abs(dr) / ds;
                    bool lin = sin_a < T(1) - T(1e-9);
                    for (const auto &x : balls)
                        lin = lin && std::abs(x.r - (ba.r + dr * ((x.c - ca) * unit(axis)) / ds)) <= tol;
                    if (lin)
                    {
                        const auto z = dr > T(0) ? unit(axis) : T(-1) * unit(axis);
                        const auto &near = dr > T(0) ? ba : bb;
                        prim = Primitive{2, near.c - (near.r / sin_a) * z, z, T(0), T(0), std::asin(sin_a)};
                    }
                }
                else if (constant)
                {
                    const auto &cm = balls[nc / 2];
                    if (const auto cc = fillet_detail::circle3(ca, cm.c, q.closed ? balls[nc / 4].c : cb); cc)
                    {
                        auto [o3, z3, R3] = *cc;
                        // (the axis such that the centres turn positively round it along the guide)
                        if (cross(ca - o3, balls[1].c - o3) * z3 < T(0))
                            z3 = T(-1) * z3;
                        bool on_circle = true;
                        for (const auto &x : balls)
                            on_circle = on_circle && std::abs((x.c - o3) * z3) <= tol && std::abs(norm(x.c - o3) - R3) <= tol;
                        if (on_circle)
                            prim = Primitive{3, o3, z3, R3, (r_lo + r_hi) / T(2), T(0)};
                    }
                }
            }
            // the checks between the stations (and at them): the arcs exact on the primitive
            bool exact = prim.has_value();
            for (int i = 0; exact && i <= 2 * ns; ++i)
            {
                const auto st = station(a + (b - a) * T(i) / T(2 * ns));
                const auto arc = fillet_detail::arc_through(*st.m, st.p1, st.p2, *st.via);
                for (int j = 0; j <= 8 && exact; ++j)
                {
                    const auto p = arc.value(T(j) / T(8));
                    const auto [d, n] = measure(*prim, p);
                    const auto ne = unit(p - st.c);
                    exact = d <= o.approx_tol / T(2) && norm(cross(n, ne)) <= o.angular_tol / T(2);
                }
            }
            if (exact)
            {
                // the contacts: their pcurves on their faces through the stations, on the primitive within tol
                std::array<std::shared_ptr<BSCurve<T, 2>>, 2> pc;
                for (std::size_t k = 0; k < 2 && exact; ++k)
                {
                    // (the parameters within 1e-9 of those of the stations: the contacts on their faces exactly)
                    pc[k] = fit.template operator()<2>([&](T t) { return ball_of(raw(t)).uv[2 * k]; }, fillet_detail::view_periods(*sup[2 * k].surface),
                                                       T(1e-9) * (T(1) + norm(ba.uv[2 * k])));
                    exact = pc[k] != nullptr;
                    for (int i = 0; exact && i <= 4 * ns; ++i)
                    {
                        const T t = a + (b - a) * T(i) / T(4 * ns);
                        const auto uv = pc[k]->value(t);
                        exact = measure(*prim, sup[2 * k].surface->value(uv[0], uv[1])).first <= tol;
                    }
                }
                // (the centre line within tol: it locates the balls, the surface is the primitive; the
                // speed of a guide from a revolution may kink, its centres then no smoother)
                const auto spine = exact ? fit.template operator()<3>([&](T t) { return ball_of(raw(t)).c; }, std::array<T, 2>{}, tol) : nullptr;
                exact = exact && spine;
                if (exact)
                {
                    const auto &pr = *prim;
                    // the frame: x toward the contact with M at the first station (the seam opposite it)
                    auto dx = pr.kind == 3 ? ba.c - pr.o : ba.p[1] - (pr.kind == 2 ? pr.o : ba.c);
                    dx = unit(dx - (dx * pr.z) * pr.z);
                    const Frame3<T> f{ax2<T, 3>{pr.o, pr.z, dx}};
                    constexpr T pi = std::numbers::pi_v<T>;
                    T u1 = std::numeric_limits<T>::infinity(), u2 = -u1, v1 = u1, v2 = -u1;
                    if (pr.kind != 3)
                    {
                        // the angle round the axis of the contacts (both sides of the contact with M), v along the axis
                        for (const auto &x : balls)
                            for (std::size_t k : {std::size_t{0}, std::size_t{2}})
                            {
                                const auto w = x.p[k] - pr.o;
                                const T u = std::atan2(w * f.y, w * f.x);
                                u1 = std::min(u1, u), u2 = std::max(u2, u);
                                const T v = w * pr.z;
                                v1 = std::min(v1, v), v2 = std::max(v2, v);
                            }
                        if (!(u1 > -pi + T(1e-6) && u2 < pi - T(1e-6)))
                            exact = false;
                        if (exact && pr.kind == 1)
                            rb.surface = std::make_shared<CylindricalSurface<T>>(pr.r, Frame3<T>{ax2<T, 3>{ba.c, pr.z, dx}},
                                                                                 std::array<T, 4>{u1, u2, v1 - (ba.c - pr.o) * pr.z, v2 - (ba.c - pr.o) * pr.z});
                        else if (exact)
                            rb.surface = std::make_shared<ConicalSurface<T>>(T(0), pr.alpha, f, std::array<T, 4>{u1, u2, v1, v2});
                    }
                    else
                    {
                        // u the angle of the centres round the axis (continuous along the guide: the
                        // axis turned to make it grow), v the angle of the contacts round the circle of
                        // the centres, on the side of the contact with M
                        auto angle = [&](const point<T, 3> &c) { const auto w = c - pr.o; return std::atan2(w * f.y, w * f.x); };
                        std::vector<T> us;
                        for (const auto &x : balls)
                        {
                            T u = angle(x.c);
                            if (!us.empty())
                                u += T(2) * pi * std::round((us.back() - u) / (T(2) * pi));
                            us.push_back(u);
                        }
                        u1 = us.front(), u2 = q.closed ? us.front() + T(2) * pi : us.back();
                        T vm_first{};
                        for (std::size_t i = 0; i < balls.size() && exact; ++i)
                        {
                            const auto &x = balls[i];
                            const auto e = f.radial(us[i]);
                            auto minor_angle = [&](const point<T, 3> &p) { const auto w = p - (pr.o + pr.R * e); return std::atan2(w * pr.z, w * e); };
                            // (the contact with M continuous from station to station: atan2 jumps at pi, the bottom of a groove)
                            T vm = minor_angle(x.p[1]);
                            if (i > 0)
                                vm += T(2) * pi * std::round((vm_first - vm) / (T(2) * pi));
                            else
                                vm_first = vm;
                            for (std::size_t k : {std::size_t{0}, std::size_t{2}})
                            {
                                T v = minor_angle(x.p[k]);
                                v += T(2) * pi * std::round((vm - v) / (T(2) * pi));
                                v1 = std::min({v1, v, vm}), v2 = std::max({v2, v, vm});
                            }
                        }
                        if (exact && !(v2 - v1 < T(2) * pi - T(1e-6)))
                            exact = false;
                        if (exact)
                            rb.surface = std::make_shared<ToroidalSurface<T>>(pr.R, pr.r, f, std::array<T, 4>{u1, u2, v1, v2});
                    }
                    if (exact)
                    {
                        rb.exact = true;
                        rb.variable = pr.kind == 2;
                        rb.spine = spine;
                        for (std::size_t k = 0; k < 2; ++k)
                        {
                            rb.contacts[k].pcurve = pc[k];
                            rb.contacts[k].curve = std::make_shared<CurveOnSurface<T, 3>>(pc[k], rb.contacts[k].support);
                        }
                    }
                    else
                        rb.surface = nullptr;
                }
            }
            if (!rb.surface)
            {
                rb.exact = false;
                // a station where the guide is below C3, and where a contact crosses a knot of its face below C3
                std::vector<T> breaks;
                for (const T k : guide_knots(3))
                    if (k > a && k < b)
                        breaks.push_back(k);
                for (std::size_t k = 0; k < 3; ++k)
                    for (std::size_t d = 0; d < 2; ++d)
                        for (const T x : fillet_detail::weak_knots(*sup[k].surface, d))
                            for (int i = 0; i < ns; ++i)
                            {
                                auto g = [&](T t) { return ball_of(raw(t)).uv[k][d] - x; };
                                T tl = at(i), th = at(i + 1), gl = g(tl);
                                if (!(gl * g(th) < T(0)))
                                    continue;
                                for (int j = 0; j < 60 && th - tl > T(1e-13) * (T(1) + std::abs(a) + std::abs(b)); ++j)
                                {
                                    const T mdl = (tl + th) / T(2), gm = g(mdl);
                                    if (gm * gl > T(0))
                                        tl = mdl, gl = gm;
                                    else
                                        th = mdl;
                                }
                                breaks.push_back((tl + th) / T(2));
                            }
                // creases of the skin (C0, its derivatives on either side): where the curvature of the
                // guide jumps (below C2: a line into an arc of circle), and where a contact crosses a
                // knot of its face below C2; the stations are no smoother there, a smooth skin does not
                // converge (PR 4, code review I-2). Only where the curvature jumps indeed, on either
                // side of the knot: a knot where only the parameter breaks (a profile C3 in geometry,
                // its knots of multiplicity 3) keeps the skin smooth (follow-up of the review)
                const T eps = T(1e-7);
                const T jump_tol = T(1e-4);
                // (the curvature vector of the guide just before and just after t)
                auto guide_jumps = [&](T t) {
                    auto kappa = [&](T u) {
                        const auto at = [&](std::size_t d) { return q.closed ? on_edge(u, d) : guide->value(std::clamp(u, lo, hi), d); };
                        const auto d1 = at(1), d2 = at(2);
                        const T v2 = d1 * d1;
                        return (d2 - ((d2 * d1) / v2) * d1) / v2;
                    };
                    const T h = eps * (b - a);
                    const auto k0 = kappa(t - h), k1 = kappa(t + h);
                    return norm(k1 - k0) > jump_tol * (norm(k0) + norm(k1) + T(1) / r0);
                };
                // (the normal curvature of s along its parameter d just before and just after x, at uv)
                auto surface_jumps = [&](const Surface<T, 3> &sf, point<T, 2> uv, std::size_t d, T x) {
                    const auto bd = sf.bounds();
                    const T h = eps * (bd[2 * d + 1] - bd[2 * d]);
                    std::array<T, 2> kk{};
                    for (int side = 0; side < 2; ++side)
                    {
                        uv[d] = x + (side == 0 ? -h : h);
                        const auto sd = d == 0 ? sf.value(uv[0], uv[1], 1, 0) : sf.value(uv[0], uv[1], 0, 1);
                        kk[std::size_t(side)] = bending(sf, uv, unit(sd), normal_direction(sf, uv[0], uv[1]));
                    }
                    return std::abs(kk[1] - kk[0]) > jump_tol * (std::abs(kk[0]) + std::abs(kk[1]) + T(1) / r0);
                };
                fillet_detail::SectionOf<T> sec;
                for (const T k : guide_knots(2))
                    if (k > a && k < b && guide_jumps(k))
                        sec.creases.push_back(k);
                if (const auto *cs = dynamic_cast<const CurveOnSurface<T, 3> *>(ed.curve.get()))
                    for (const auto &x : guide_crossings([](const Surface<T, 3> &sf, std::size_t d) { return surface_knots_below(sf, d, 2); }))
                        if (x.t > a && x.t < b && (guide_jumps(x.t) || surface_jumps(*cs->p_basisSurface(), x.uv, x.d, x.x)))
                            sec.creases.push_back(x.t);
                for (std::size_t k = 0; k < 3; ++k)
                    for (std::size_t d = 0; d < 2; ++d)
                        for (const T x : surface_knots_below(*sup[k].surface, d, 2))
                            for (int i = 0; i < ns; ++i)
                            {
                                const T p = fillet_detail::view_periods(*sup[k].surface)[d];
                                auto g = [&](T t) {
                                    const T y = ball_of(raw(t)).uv[k][d] - x;
                                    return p > T(0) ? y - p * std::round(y / p) : y;
                                };
                                T tl = at(i), th = at(i + 1), gl = g(tl);
                                const T gh = g(th);
                                if (!(gl * gh < T(0)) || (p > T(0) && std::abs(gh - gl) > p / T(2)))
                                    continue;
                                for (int j = 0; j < 60 && th - tl > T(1e-13) * (T(1) + std::abs(a) + std::abs(b)); ++j)
                                {
                                    const T mdl = (tl + th) / T(2), gm = g(mdl);
                                    if (gm * gl > T(0))
                                        tl = mdl, gl = gm;
                                    else
                                        th = mdl;
                                }
                                const T tc = (tl + th) / T(2);
                                if (surface_jumps(*sup[k].surface, ball_of(raw(tc)).uv[k], d, x))
                                    sec.creases.push_back(tc);
                            }
                rb.variable = true;
                auto sk = fillet_detail::with_edge(eid, [&] {
                    return fillet_detail::skinned(station, std::array<const Surface<T, 3> *, 2>{sup[0].surface.get(), sup[2].surface.get()}, a, b, o.approx_tol,
                                                  o.angular_tol, breaks, sec);
                });
                rb.surface = sk.surface;
                rb.deviation = sk.deviation;
                rb.spine = sk.spine;
                for (std::size_t k = 0; k < 2; ++k)
                {
                    rb.contacts[k].pcurve = sk.pcurves[k];
                    rb.contacts[k].curve = std::make_shared<CurveOnSurface<T, 3>>(sk.pcurves[k], rb.contacts[k].support);
                }
            }

            // (the contacts on a side seen past its seam, brought into the bounds of the face; the side
            // whose seam moves, into [u0, u0 + period], the parameters of its surface once moved)
            for (std::size_t k = 0; k < 2; ++k)
                if (move && move->wanted && 2 * k == move->side)
                {
                    const auto &pc0 = rb.contacts[k].pcurve;
                    // (its smaller end at u0: the contact runs the period one way or the other)
                    const T x = std::min(pc0->value(rb.t1)[move->d], pc0->value(rb.t2)[move->d]);
                    point<T, 2> shift{};
                    shift[move->d] = -move->period * std::round((x - move->u0) / move->period);
                    auto pc = shifted_pcurve(pc0, shift);
                    if (!pc)
                        blend_detail::refuse<T>(op, "the contact on a side whose seam moves is not a B-spline (not handled)", {q.f[2 * k]});
                    // (the seam put on a knot a little off the contact: its poles past [u0, u0 +
                    // period] by as much brought onto it, as `into_bounds`)
                    if (auto *bs = dynamic_cast<BSCurve<T, 2> *>(pc.get()))
                    {
                        auto poles = bs->poles();
                        const T lo2 = move->u0, hi2 = move->u0 + move->period, eps = T(2e-8) * move->period;
                        for (auto &x : poles)
                            if ((x[move->d] < lo2 && x[move->d] >= lo2 - eps) || (x[move->d] > hi2 && x[move->d] <= hi2 + eps))
                                x[move->d] = std::clamp(x[move->d], lo2, hi2);
                        pc = std::make_shared<BSCurve<T, 2>>(poles, bs->knotsFlats(), bs->degree());
                    }
                    rb.contacts[k].pcurve = pc;
                    rb.contacts[k].curve = std::make_shared<CurveOnSurface<T, 3>>(pc, rb.contacts[k].support);
                }
                else if (const auto *sv = dynamic_cast<const SeamlessSurface<T> *>(sup[2 * k].surface.get()))
                {
                    auto pc = fillet_detail::into_bounds(rb.contacts[k].pcurve, *sv, tol);
                    if (!pc)
                        blend_detail::refuse<T>(op, "a contact crossing the seam of a side that closes without being periodic (a closed B-spline), the loop not starting there",
                                                {q.f[2 * k]});
                    rb.contacts[k].pcurve = pc;
                    rb.contacts[k].curve = std::make_shared<CurveOnSurface<T, 3>>(pc, rb.contacts[k].support);
                }
            // ---- the contacts within their faces: on the sides as those of a fillet of an edge;
            // on the middle face, in at the middle of the guide and out only across an end of it
            if (piece)
            {
                // a piece of a chain (PR 7): its ends where the contacts pass from a face to the
                // next one (on their common edge), each contact within its face inside the piece
                for (std::size_t k = 0; k < 2; ++k)
                {
                    const auto &sd = q.side[2 * k];
                    const auto fbox = classify_detail::face_uv_box(m, sd.face);
                    const auto per = fillet_detail::periods_of(*m.face(sd.face).surface, tol);
                    for (int i = 1; i < 16; ++i)
                    {
                        const T t = rb.t1 + (rb.t2 - rb.t1) * T(i) / T(16);
                        const auto p = rb.contacts[k].curve->value(t);
                        const auto y = extrema_surf_pnt(*m.face(sd.face).surface, p, tol / T(100), std::array<std::size_t, 2>{10, 10});
                        if (!(y[2] <= T(10) * tol) ||
                            classify(m, sd.face, fillet_detail::into_face(per, fbox, point<T, 2>{y[0], y[1]}), tol) == Location::Out)
                            fillet_detail::refuse<T>(BuildErrc::NonGeneric, RefusalReason::TooLarge, op, "a contact runs off its face (beyond the width of the face)",
                                                     {eid, sd.face});
                    }
                }
            }
            else
            {
                fillet_detail::check_on_face(m, q.side[0], *rb.contacts[0].pcurve, ed, rb.t1, rb.t2, tol, op, eid);
                // (on F2 between the stations at the ends of its edge with M, not those of the guide: an
                // oblique end puts them apart, the middle of the guide off F2)
                {
                    auto foot = [&](VertexId v) {
                        const T t0 = v == (q.same ? ed2.v1 : ed2.v2) ? ed.u1 : ed.u2;
                        return std::clamp(extrema_curve_point(*guide, m.vertex(v).pnt, t0, T(1e-14) * (T(1) + std::abs(b - a)))[0], a, b);
                    };
                    if (q.closed)
                        fillet_detail::check_on_face(m, q.side[2], *rb.contacts[1].pcurve, ed2, rb.t1, rb.t2, tol, op, q.guide[1]);
                    else
                        fillet_detail::check_on_face(m, q.side[2], *rb.contacts[1].pcurve, ed2, foot(ed2.v1), foot(ed2.v2), tol, op, q.guide[1]);
                }
            }
            if (!piece)
            {
                const auto fbox = classify_detail::face_uv_box(m, q.f[1]);
                const auto per = fillet_detail::periods_of(*q.side[1].surface, tol);
                for (int i = 0; i <= 16; ++i)
                {
                    const T t = rb.t1 + (rb.t2 - rb.t1) * T(i) / T(16);
                    const auto bl = ball_of(raw(t));
                    if (classify(m, q.f[1], fillet_detail::into_face(per, fbox, bl.uv[1]), tol) != Location::Out)
                        continue;
                    const auto across = fillet_detail::nearest_edge(m, q.f[1], EdgeId{}, bl.p[1]);
                    const bool at_end = across && (std::ranges::contains(q.ends[0], *across) || std::ranges::contains(q.ends[1], *across));
                    if (i == 8 || !at_end)
                        blend_detail::refuse<T>(op, "the ball of the full round leaves the middle face (it touches it beyond one of its sides)", {q.f[1]});
                }
            }
            fillet_detail::on_blend(rb, std::max(o.intersect.tol, tol / T(10)), true);
            // ---- the rounded ends (PR 6): the last ball, on the axis of the end face
            for (std::size_t k = 0; k < 2; ++k)
                if (q.cap[k])
                    rb.caps.push_back(cap_of(m, q, rb, k, *guide, [&](T t) { return ball_of(raw(t)); }, o, op));
                else if (nears && q.near[k] > T(0))
                    // (a nearly tangent end: what it would need to be a rounded end, for the refusal
                    // of its free end; nothing where it could not be one)
                    try
                    {
                        CapMeasure<T> cm;
                        cap_of(m, q, rb, k, *guide, [&](T t) { return ball_of(raw(t)); }, o, op, &cm);
                        (*nears)[k] = cm;
                    }
                    catch (const std::exception &)
                    {
                    }
            return rb;
        }

        /**
         * The pcurve on F2 of the guide put in the place of the other edge of M (its pcurve pc
         * there, on the parameter of that edge): at the parameter t of the guide, the point of
         * the old pcurve where the plane normal to the guide at t meets the other edge (the
         * correspondence of the stations), interpolated (cubic) through 2^k + 1 points, doubled
         * from 16 until within 1e-9 of the old pcurve between them. Not the segment between the
         * ends of the old pcurve (PR 3): for a closed edge they are the same point, and a curved
         * pcurve (an arc of circle on a plane) is not its chord.
         */
        template <std::floating_point T>
        auto guide_on_other(const Model<T> &m, const Setup<T> &q, const std::shared_ptr<Curve<T, 2>> &pc) -> std::shared_ptr<Curve<T, 2>>
        {
            const auto &g = m.edge(q.guide[0]), &g2 = m.edge(q.guide[1]);
            const T period = g2.u2 - g2.u1;
            // the parameter on the other edge of the point in the plane normal to the guide at t, from s0
            auto across = [&](T t, T s0) {
                const auto p = g.curve->value(t), te = fillet_detail::unit(g.curve->value(t, 1));
                T s = s0;
                for (int i = 0; i < 40; ++i)
                {
                    auto sv = s;
                    if (q.closed)
                        sv = g2.u1 + std::fmod(std::fmod(s - g2.u1, period) + period, period);
                    const T h = (g2.curve->value(sv) - p) * te, dh = g2.curve->value(sv, 1) * te;
                    if (!(std::abs(dh) > T(1e-14)))
                        break;
                    const T step = h / dh;
                    s -= step;
                    if (!q.closed)
                        s = std::clamp(s, g2.u1, g2.u2);
                    if (std::abs(step) <= T(1e-15) * (T(1) + std::abs(s)))
                        break;
                }
                return s;
            };
            auto on_old = [&](T s) {
                if (q.closed)
                    s = g2.u1 + std::fmod(std::fmod(s - g2.u1, period) + period, period);
                return pc->value(s);
            };
            // the start: the end of the other edge at the start of the guide
            const T s_start = q.closed ? across(g.u1, (q.same ? g2.u1 : g2.u2)) : (q.same ? g2.u1 : g2.u2);
            std::shared_ptr<Curve<T, 2>> best;
            for (std::size_t n = 16; n <= 1024; n *= 2)
            {
                points_vector<T, 2> pts;
                std::vector<T> ts, ss;
                T s = s_start;
                for (std::size_t i = 0; i <= n; ++i)
                {
                    const T t = i == n ? g.u2 : g.u1 + (g.u2 - g.u1) * T(i) / T(n);
                    s = i == 0 ? s_start : across(t, s);
                    ts.push_back(t), ss.push_back(s), pts.push_back(on_old(s));
                }
                if (!q.closed)
                    pts.front() = on_old(q.same ? g2.u1 : g2.u2), pts.back() = on_old(q.same ? g2.u2 : g2.u1);
                auto c = std::make_shared<BSCurve<T, 2>>(interpolate(pts, ts, 3));
                best = c;
                T dev{};
                for (std::size_t i = 0; i < n; ++i)
                {
                    const T t = (ts[i] + ts[i + 1]) / T(2);
                    dev = std::max(dev, norm(c->value(t) - on_old(across(t, (ss[i] + ss[i + 1]) / T(2)))));
                }
                if (dev <= T(1e-9))
                    break;
            }
            return best;
        }

        /**
         * The middle face of the setup q (on a copy ns of the solid) collapsed onto the guide
         * (file header): M out of its shell and erased, its edge with F2 replaced by the guide in
         * F2, its edges at each end reduced to the vertex of the guide there (out of the wires of
         * the end faces), the vertices of the other edge replaced by those of the guide.
         */
        template <std::floating_point T>
        void collapse(Model<T> &m, SolidId ns, const Setup<T> &q)
        {
            const blend_detail::SolidView<T> sv{m, ns};
            const auto &g = m.edge(q.guide[0]);
            const auto g2 = m.edge(q.guide[1]);
            // the use of the guide by F2: its use of the other edge, reversed where the guide runs
            // against it. (Not the use of the guide by M: a use is relative to the orientation of its
            // face in the shell, and F2 may be reversed there where M is not, the bottom of a disc
            // under its rim; its contact then turned the wrong way, "outer wire not direct")
            for (auto wid : m.face(q.f[2]).wires)
                for (auto &ce : m.wire(wid).coedges)
                    if (ce.edge == q.guide[1])
                    {
                        const Orientation og = q.same ? ce.orient : (ce.orient == Orientation::Forward ? Orientation::Reversed : Orientation::Forward);
                        ce = CoEdge<T>{q.guide[0], og, guide_on_other(m, q, ce.pcurve)};
                    }
            // the vertices of the ends of M: those of the guide
            std::map<VertexId, VertexId> to;
            for (std::size_t k = 0; k < 2; ++k)
            {
                const VertexId v = k == 0 ? g.v1 : g.v2;
                for (auto e : q.ends[k])
                    for (auto x : {m.edge(e).v1, m.edge(e).v2})
                        if (x != v)
                            to[x] = v;
            }
            std::set<EdgeId> gone{q.guide[1]};
            for (const auto &run : q.ends)
                gone.insert(run.begin(), run.end());
            const auto sh = sv.shell_of(q.f[1]);
            std::erase_if(m.shell(sh).faces, [&](const FaceUse &fu) { return fu.face == q.f[1]; });
            for (auto wid : m.face(q.f[1]).wires)
                m.erase(wid);
            m.erase(q.f[1]);
            for (const auto &fu : sv.faces())
            {
                if (fu.face == q.f[1])
                    continue;
                for (auto wid : m.face(fu.face).wires)
                {
                    std::erase_if(m.wire(wid).coedges, [&](const CoEdge<T> &ce) { return gone.contains(ce.edge); });
                    for (const auto &ce : m.wire(wid).coedges)
                    {
                        auto &e = m.edge(ce.edge);
                        if (const auto it = to.find(e.v1); it != to.end())
                            e.v1 = it->second;
                        if (const auto it = to.find(e.v2); it != to.end())
                            e.v2 = it->second;
                    }
                }
            }
            for (auto e : gone)
                m.erase(e);
            for (const auto &[x, v] : to)
                m.erase(x);
        }
        /**
         * The closed curve c on [u1, u2] starting at t instead (u1 < t < u2), parametrized over
         * [t, t + u2 - u1], the same points at the same parameters modulo the period: a B-spline
         * trimmed at t and its two pieces joined the other way round, the first one moved by
         * c(u2) - c(u1) (zero for a closed curve; a period for the pcurve of a seam-crossing loop on
         * a closed surface), exact; an ellipse on the turn from t; a curve on a surface its 2D curve
         * so, on `onto` where given (the surface whose seam moved: the 2D curve then in its moved
         * parameters). c itself for t at an end; nullptr for another curve.
         */
        template <std::floating_point T, std::size_t dim>
        auto restarted(const std::shared_ptr<Curve<T, dim>> &c, T u1, T u2, T t, const Surface<T, 3> *from = nullptr,
                       const std::shared_ptr<Surface<T, 3>> &onto = nullptr) -> std::shared_ptr<Curve<T, dim>>
        {
            const T eps = T(1e-12) * (T(1) + u2 - u1);
            if (!c || t <= u1 + eps || t >= u2 - eps)
                return c;
            auto go = [&](const auto &bs) -> std::shared_ptr<Curve<T, dim>> {
                using C = std::remove_cvref_t<decltype(bs)>;
                auto before = bs, after = bs;
                before.trim(u1, t);
                after.trim(t, u2);
                if constexpr (dim == 2)
                {
                    const auto wrap = bs.value(u2) - bs.value(u1);
                    if (norm(wrap) > T(0))
                        translate(before, wrap);
                }
                const auto joined = join(after, before);
                // (its ends on t and t + u2 - u1 exactly: the join adds the ranges, a few units in
                // the last place off, and an evaluation at the end of the edge then throws)
                auto k = joined.knotsFlats();
                const T end = t + (u2 - u1), ek = T(1e-12) * (T(1) + std::abs(end));
                for (auto &x : k)
                    if (std::abs(x - t) <= ek)
                        x = t;
                    else if (std::abs(x - end) <= ek)
                        x = end;
                return std::make_shared<C>(joined.poles(), k, joined.degree());
            };
            if (const auto *b = dynamic_cast<const BSCurve<T, dim> *>(c.get()))
                return go(*b);
            if (const auto *b = dynamic_cast<const BSCurveRational<T, dim> *>(c.get()))
                return go(*b);
            if constexpr (dim == 3)
            {
                if (const auto *e = dynamic_cast<const EllipseCurve<T> *>(c.get()))
                    return std::make_shared<EllipseCurve<T>>(e->radius1(), e->radius2(), e->frame(), t, t + (u2 - u1));
                if (const auto *cs = dynamic_cast<const CurveOnSurface<T, 3> *>(c.get()))
                    if (auto pc = restarted<T, 2>(cs->p_basisCurve(), u1, u2, t))
                    {
                        // (a loop across the seam of its surface: on the surface whose seam moved,
                        // whose parameters run on past it; another closed surface cannot)
                        const auto p1 = cs->p_basisCurve()->value(u1), p2 = cs->p_basisCurve()->value(u2);
                        if (norm(p2 - p1) == T(0))
                            return std::make_shared<CurveOnSurface<T, 3>>(pc, cs->p_basisSurface());
                        if (from && onto && cs->p_basisSurface().get() == from)
                            return std::make_shared<CurveOnSurface<T, 3>>(pc, onto);
                        if (dynamic_cast<const ElementarySurface<T> *>(cs->p_basisSurface().get()))
                            return std::make_shared<CurveOnSurface<T, 3>>(pc, cs->p_basisSurface());
                    }
            }
            return nullptr;
        }

        /// The B-spline surface bs with its parameters u and v swapped (its poles transposed).
        template <typename S>
        auto transposed(const S &bs) -> S
        {
            const auto nu = bs.nPolesU(), nv = bs.nPolesV();
            auto poles = bs.poles();
            decltype(poles) t(poles.size());
            for (std::size_t j = 0; j < nv; ++j)
                for (std::size_t i = 0; i < nu; ++i)
                    t[j + i * nv] = poles[i + j * nu];
            return S{t, bs.knotsFlatsV(), bs.knotsFlatsU(), bs.degreeV(), bs.degreeU()};
        }

        /**
         * The surface s with its seam in the direction mv.d moved to mv.u0 (PR 5 of stage 8), over
         * [u0, u0 + period] in that direction, the same points at the same parameters modulo the
         * period: a primitive on another turn of its box (`with_box`); a B-spline closing in u
         * without being periodic split at u0 (`split_u`) and its two pieces joined the other way
         * round (`join`), the first one after its period, exact; one closing in v so, transposed
         * before and after. Refused otherwise (another surface).
         */
        template <std::floating_point T>
        auto moved_surface(const std::shared_ptr<Surface<T, 3>> &s, const SeamMove<T> &mv, FaceId f, const std::string &op) -> std::shared_ptr<Surface<T, 3>>
        {
            if (const auto *es = dynamic_cast<const ElementarySurface<T> *>(s.get()))
            {
                auto box = es->bounds();
                box[2 * mv.d] = mv.u0, box[2 * mv.d + 1] = mv.u0 + mv.period;
                return es->with_box(box);
            }
            auto go = [&](const auto &bs0) -> std::shared_ptr<Surface<T, 3>> {
                using S = std::remove_cvref_t<decltype(bs0)>;
                // (closing in v: moved in u on the transposed surface, transposed back)
                const S bs = mv.d == 0 ? bs0 : transposed(bs0);
                const auto [u1, u2, v1, v2] = bs.bounds();
                if (!(std::abs(u2 - u1 - mv.period) <= T(1e-9) * (T(1) + mv.period)))
                    blend_detail::refuse<T>(op, "a side whose seam would move does not close over its bounds (not handled): align the seams of the sides", {f});
                const T eps = T(1e-12) * (T(1) + u2 - u1);
                if (mv.u0 <= u1 + eps || mv.u0 >= u2 - eps)
                    return s;
                const auto [first, second] = split_u(bs, mv.u0);
                auto ku = first.knotsFlatsU();
                for (auto &k : ku)
                    k += u2 - u1;
                const S after{first.poles(), ku, first.knotsFlatsV(), first.degreeU(), first.degreeV()};
                const S j = join(second, after);
                // (its ends on u0 and u0 + period exactly: the join adds the ranges, a few units in
                // the last place off, and a contact on the seam then evaluates out of bounds)
                auto kj = j.knotsFlatsU();
                const T end = mv.u0 + (u2 - u1), ek = T(1e-12) * (T(1) + std::abs(end));
                for (auto &x : kj)
                    if (std::abs(x - mv.u0) <= ek)
                        x = mv.u0;
                    else if (std::abs(x - end) <= ek)
                        x = end;
                const S joined{j.poles(), kj, j.knotsFlatsV(), j.degreeU(), j.degreeV()};
                return std::make_shared<S>(mv.d == 0 ? joined : transposed(joined));
            };
            if (const auto *bs = dynamic_cast<const BSSurface<T, 3> *>(s.get()))
                return go(*bs);
            if (const auto *bs = dynamic_cast<const BSSurfaceRational<T, 3> *>(s.get()))
                return go(*bs);
            blend_detail::refuse<T>(op, "a side whose seam would move is neither a primitive nor a B-spline (not handled): align the seams of the sides", {f});
        }

        /**
         * The seam edge and the other closed edge of the side f, a band between its closed edge
         * top with M and one other closed edge, joined by its seam edge (one wire: those two edges
         * and the seam twice), the side whose seam `move_seam` moves; nullopt otherwise.
         */
        template <std::floating_point T>
        auto band_edges(const Model<T> &m, FaceId f, EdgeId top) -> std::optional<std::array<EdgeId, 2>>
        {
            if (m.face(f).wires.size() != 1)
                return std::nullopt;
            const auto &old = m.wire(m.face(f).wires.front()).coedges;
            if (old.size() != 4)
                return std::nullopt;
            std::optional<EdgeId> seam, bottom;
            for (const auto &ce : old)
            {
                const auto n = std::ranges::count_if(old, [&](const CoEdge<T> &x) { return x.edge == ce.edge; });
                if (n == 2)
                    seam = ce.edge;
                else if (ce.edge != top)
                    bottom = ce.edge;
            }
            if (!seam || !bottom || m.edge(top).v1 != m.edge(top).v2 || m.edge(*bottom).v1 != m.edge(*bottom).v2 || !std::ranges::contains(old, top, &CoEdge<T>::edge))
                return std::nullopt;
            return std::array<EdgeId, 2>{*seam, *bottom};
        }

        /**
         * The seam of the side mv.side moved on the copy ns (PR 5 of stage 8), before M collapses:
         * the side a band between its edge with M and one other closed edge, joined by its seam
         * edge (one wire: those two edges and the seam twice); refused otherwise. Its surface
         * moved (`moved_surface`); its edge with M replaced by the same closed edge starting where
         * the new seam meets it (a temporary curve: the edge is replaced by the guide when M
         * collapses); its other closed edge starting there (`restarted`: its curve, and its pcurve in
         * its other face, exact), its vertex on the new seam; the new seam the segment at u0 on the
         * moved surface; the face built again on them
         * (`make_face_use`, its pcurves projected), in the place of the side in the shell. The
         * setup qc updated: the new face, the new edge with M.
         */
        template <std::floating_point T>
        void move_seam(Model<T> &m, SolidId ns, Setup<T> &qc, const SeamMove<T> &mv, T tol, const std::string &op)
        {
            const FaceId f = qc.f[mv.side];
            const EdgeId top = qc.guide[mv.side == 0 ? 0 : 1];
            // (the seam moved is that of the side given second: given first, the seam of the other
            // would be the one moved, advised only if the other is a band; code review of a8861f9)
            auto not_a_band = [&] [[noreturn]] () {
                const bool other_band = band_edges(m, qc.f[mv.side == 0 ? 2 : 0], qc.guide[mv.side == 0 ? 1 : 0]).has_value();
                blend_detail::refuse<T>(op,
                                        std::string("a side whose seam would move is not a band between its edge with the middle face and one other closed edge (not handled): ") +
                                            (other_band ? "give this side first (the seam of the other is then the one moved), or align the seams of the sides"
                                                        : "align the seams of the sides"),
                                        {f});
            };
            const auto band = band_edges(m, f, top);
            if (!band)
                not_a_band();
            const auto old = m.wire(m.face(f).wires.front()).coedges;
            const auto [seam, bottom] = *band;
            const auto srf = moved_surface(m.face(f).surface, mv, f, op);
            const std::size_t d = mv.d;
            // (the parameter of a closed edge of the side where its pcurve there reaches u0, modulo the period)
            auto at_u0 = [&](const CoEdge<T> &ce) -> T {
                const auto &e = m.edge(ce.edge);
                auto g = [&](T t) {
                    const T y = ce.pcurve->value(t)[d] - mv.u0;
                    return y - mv.period * std::round(y / mv.period);
                };
                constexpr int n = 512;
                for (int i = 0; i < n; ++i)
                {
                    T lo = e.u1 + (e.u2 - e.u1) * T(i) / T(n), hi = e.u1 + (e.u2 - e.u1) * T(i + 1) / T(n), glo = g(lo);
                    const T ghi = g(hi);
                    if (std::abs(glo) <= T(1e-13) * mv.period)
                        return lo;
                    if (!(glo * ghi < T(0)) || std::abs(ghi - glo) > mv.period / T(2))
                        continue;
                    for (int j = 0; j < 80 && hi - lo > T(1e-15) * (T(1) + std::abs(e.u2 - e.u1)); ++j)
                    {
                        const T mid = (lo + hi) / T(2), gm = g(mid);
                        if (gm * glo > T(0))
                            lo = mid, glo = gm;
                        else
                            hi = mid;
                    }
                    return (lo + hi) / T(2);
                }
                not_a_band();
            };
            const auto &ct = *std::ranges::find(old, top, &CoEdge<T>::edge);
            const auto &cb = *std::ranges::find(old, bottom, &CoEdge<T>::edge);
            const T t_top = at_u0(ct), t_bot = at_u0(cb);
            const T v_top = ct.pcurve->value(t_top)[1 - d], v_bot = cb.pcurve->value(t_bot)[1 - d];
            // the edge with M from where the new seam meets it
            const Edge<T> et = m.edge(top);
            const T len = et.u2 - et.u1;
            const auto vt = m.add(Vertex<T>{et.curve->value(t_top), et.tol});
            const auto top2 = m.add(Edge<T>{std::make_shared<fillet_detail::LoopCurve<T>>(et.curve, et.u1, et.u2, t_top, t_top + len), t_top, t_top + len, vt, vt, et.tol});
            for (auto w : m.face(qc.f[1]).wires)
                for (auto &ce : m.wire(w).coedges)
                    if (ce.edge == top)
                        ce.edge = top2;
            // (the vertex of the other closed edge ending another edge of the solid than the old seam:
            // the seam of another closed face there, a wall in two bands one on the other; the
            // vertex stays, the edge is split at the new seam instead, code review of PR 5)
            const VertexId vb_old = m.edge(bottom).v1;
            bool pinned = false;
            {
                const blend_detail::SolidView<T> sv0{m, ns};
                for (const auto &fu : sv0.faces())
                    if (fu.face != f)
                        for (auto wid : m.face(fu.face).wires)
                            for (const auto &ce : m.wire(wid).coedges)
                                if (ce.edge != bottom && ce.edge != seam && (m.edge(ce.edge).v1 == vb_old || m.edge(ce.edge).v2 == vb_old))
                                    pinned = true;
            }
            // the other closed edge starting where the new seam meets it: its curve and its pcurve in
            // its other face restarted there (exact); its pcurve on the side computed again with it
            if (!pinned)
            {
                auto &eb = m.edge(bottom);
                const T lb = eb.u2 - eb.u1;
                auto c = restarted<T, 3>(eb.curve, eb.u1, eb.u2, t_bot, m.face(f).surface.get(), srf);
                if (!c)
                    blend_detail::refuse<T>(op, "the other closed edge of a side whose seam would move is on a curve that cannot start elsewhere (not handled): align the seams of the sides",
                                            {bottom});
                const blend_detail::SolidView<T> sv0{m, ns};
                for (const auto &fu : sv0.faces())
                {
                    if (fu.face == f)
                        continue;
                    for (auto wid : m.face(fu.face).wires)
                        for (auto &ce : m.wire(wid).coedges)
                            if (ce.edge == bottom)
                            {
                                auto pc = restarted<T, 2>(ce.pcurve, eb.u1, eb.u2, t_bot);
                                if (!pc)
                                    blend_detail::refuse<T>(op, "the other closed edge of a side whose seam would move has a pcurve that cannot start elsewhere (not handled): align the seams of the sides",
                                                            {bottom});
                                ce.pcurve = pc;
                            }
                }
                const auto vb = m.add(Vertex<T>{c->value(t_bot), std::max(eb.tol, m.vertex(eb.v1).tol)});
                auto &eb2 = m.edge(bottom);
                eb2.curve = c, eb2.u1 = t_bot, eb2.u2 = t_bot + lb, eb2.v1 = vb, eb2.v2 = vb;
                // (the bounds of the curve restarted: exactly those, see `restarted`)
                if (const auto bc = c->bounds(); std::abs(bc[1] - eb2.u2) <= T(1e-12) * (T(1) + std::abs(eb2.u2)))
                    eb2.u2 = std::min(eb2.u2, bc[1]);
            }
            // pinned: split where the new seam meets it (`split_edge`, in the wires of both faces)
            const VertexId vb_new = pinned ? unwrap(split_edge(m, bottom, t_bot)).vertex : m.edge(bottom).v1;
            // the new seam: the segment at u0 from the other edge up to the edge with M
            point<T, 2> pb{}, pt{};
            pb[d] = mv.u0, pb[1 - d] = v_bot, pt[d] = mv.u0, pt[1 - d] = v_top;
            const auto seg = std::make_shared<BSCurve<T, 2>>(points_vector<T, 2>{pb, pt}, std::vector<T>{0., 0., 1., 1.}, 1);
            const auto e_seam = m.add(Edge<T>{std::make_shared<CurveOnSurface<T, 3>>(seg, srf), T(0), T(1), vb_new, vt, m.edge(seam).tol});
            // the wire of the side, the same co-edges in the same senses: the edge with M, the new
            // seam in the sense of the old one (from the edge with M down, or up), the other closed
            // edge from its new vertex
            const bool seam_down = m.edge(seam).v1 == et.v1;
            std::vector<OrientedEdge> oes;
            for (const auto &ce : old)
            {
                if (ce.edge == top)
                    oes.push_back({top2, ce.orient});
                else if (ce.edge == seam)
                {
                    const bool down = (ce.orient == Orientation::Forward) == seam_down;
                    oes.push_back({e_seam, down ? Orientation::Reversed : Orientation::Forward});
                }
                else if (!pinned)
                    oes.push_back({ce.edge, ce.orient});
                else
                {
                    // (its two pieces as `split_edge` left them in the wire of the side, from the new seam)
                    std::vector<OrientedEdge> run;
                    for (const auto &x : m.wire(m.face(f).wires.front()).coedges)
                        if (x.edge != top && x.edge != seam)
                            run.push_back({x.edge, x.orient});
                    auto start_of = [&](const OrientedEdge &x) { return x.orient == Orientation::Forward ? m.edge(x.edge).v1 : m.edge(x.edge).v2; };
                    std::ranges::rotate(run, std::ranges::find_if(run, [&](const OrientedEdge &x) { return start_of(x) == vb_new; }));
                    oes.insert(oes.end(), run.begin(), run.end());
                }
            }
            const auto w = unwrap(make_wire_ordered(m, oes, tol));
            MakeFaceOptions<T> fo;
            fo.tol = std::max(tol, m.face(f).tol);
            const auto fu = unwrap(make_face_use(m, srf, w, std::vector<WireId>{}, fo));
            // in the place of the side in the shell
            const blend_detail::SolidView<T> sv{m, ns};
            const auto sh = sv.shell_of(f);
            for (auto &u : m.shell(sh).faces)
                if (u.face == f)
                    u = FaceUse{fu.face, fu.orient == Orientation::Forward ? u.orient : (u.orient == Orientation::Forward ? Orientation::Reversed : Orientation::Forward)};
            for (auto wid : m.face(f).wires)
                m.erase(wid);
            m.erase(f);
            m.erase(seam);
            m.erase(top);
            qc.f[mv.side] = fu.face;
            qc.guide[mv.side == 0 ? 0 : 1] = top2;
        }

        /**
         * One face on both sides (the setup q on the copy ns): split along the isoparametric
         * line halfway between its two edges with M, which must be isoparametric in the same
         * direction (a blade of one patch lofted from open sections, a U swept from one curve).
         * The pieces along the guide and along the other edge. Refused otherwise, saying to split
         * the face.
         */
        /// The pieces of the face on both sides (along the guide, along the other edge) and the ends of the cut between them.
        template <std::floating_point T>
        struct Split
        {
            std::array<FaceId, 2> pieces;
            std::array<point<T, 3>, 2> ends;
        };

        template <std::floating_point T>
        auto split_between(Model<T> &m, SolidId ns, const Setup<T> &q, T tol, const std::string &op) -> Split<T>
        {
            const blend_detail::SolidView<T> sv{m, ns};
            const FaceId f = q.f[0];
            auto refuse_split = [&] [[noreturn]] (const std::string &why) {
                blend_detail::refuse<T>(op, "the same face on both sides " + why + ": split it between its edges with the middle face (split_face) and give each piece as a side",
                                        {f});
            };
            // (a face closing across a seam: its pieces would have to be cut twice)
            for (auto w : m.face(f).wires)
                for (const auto &ce : m.wire(w).coedges)
                    if (!m.edge(ce.edge).degenerate && std::ranges::count_if(m.wire(w).coedges, [&](const CoEdge<T> &x) { return x.edge == ce.edge; }) > 1)
                        refuse_split("closing on itself across a seam (not handled)");
            const auto box = classify_detail::face_uv_box(m, f);
            std::optional<std::size_t> dir;
            std::array<T, 2> at{};
            for (std::size_t k = 0; k < 2; ++k)
            {
                const auto pc = sv.pcurve(f, q.guide[k]);
                const auto &ed = m.edge(q.guide[k]);
                if (!pc)
                    refuse_split("without a pcurve along the middle face");
                std::optional<std::size_t> d;
                for (std::size_t c = 0; c < 2 && !d; ++c)
                {
                    // (within tol in space: the step in the parameter c times the speed of the
                    // surface along it, at 17 points of the edge)
                    const T x0 = pc->value(ed.u1)[c];
                    const auto &srf = *m.face(f).surface;
                    bool iso = true;
                    for (int i = 1; i <= 16 && iso; ++i)
                    {
                        const auto uv = pc->value(ed.u1 + (ed.u2 - ed.u1) * T(i) / T(16));
                        const T speed = norm(srf.value(uv[0], uv[1], c == 0 ? 1 : 0, c == 1 ? 1 : 0));
                        iso = std::abs(uv[c] - x0) * speed <= tol;
                    }
                    if (iso)
                        d = c, at[k] = x0;
                }
                if (!d || (dir && *dir != *d))
                    refuse_split("whose edges with the middle face are not isoparametric in one direction");
                dir = d;
            }
            const std::size_t c = *dir, o = 1 - c;
            const T x = (at[0] + at[1]) / T(2);
            // the isoparametric line x across the face: from where it crosses the contour of the
            // face to where it crosses it again (an end of the face cut obliquely, the root of a
            // blade fused to its hub: not the box of the face)
            std::vector<T> cross;
            const T span = box[2 * o + 1] - box[2 * o];
            for (auto w : m.face(f).wires)
                for (const auto &ce : m.wire(w).coedges)
                {
                    const auto &ed = m.edge(ce.edge);
                    if (ed.degenerate || !ce.pcurve)
                        continue;
                    auto g = [&](T t) { return ce.pcurve->value(t)[c] - x; };
                    constexpr int n = 64;
                    for (int i = 0; i < n; ++i)
                    {
                        T lo = ed.u1 + (ed.u2 - ed.u1) * T(i) / T(n), hi = ed.u1 + (ed.u2 - ed.u1) * T(i + 1) / T(n);
                        T glo = g(lo);
                        const T ghi = g(hi);
                        T t{};
                        if (glo == T(0))
                            t = lo;
                        else if (ghi == T(0))
                            t = hi;
                        else if (glo * ghi < T(0))
                        {
                            for (int j = 0; j < 80 && hi - lo > T(1e-15) * (T(1) + std::abs(ed.u2 - ed.u1)); ++j)
                            {
                                const T mid = (lo + hi) / T(2), gm = g(mid);
                                if (gm * glo > T(0))
                                    lo = mid, glo = gm;
                                else
                                    hi = mid;
                            }
                            t = (lo + hi) / T(2);
                        }
                        else
                            continue;
                        const T y = ce.pcurve->value(t)[o];
                        if (std::ranges::none_of(cross, [&](T z) { return std::abs(z - y) <= T(1e-9) * (T(1) + span); }))
                            cross.push_back(y);
                    }
                }
            std::ranges::sort(cross);
            if (cross.size() != 2)
                refuse_split("whose isoparametric line halfway between its edges with the middle face crosses its contour " + std::to_string(cross.size()) +
                             " times, not twice (holes, or a contour that turns back)");
            point<T, 2> p0{}, p1{};
            p0[c] = x, p1[c] = x;
            p0[o] = cross[0], p1[o] = cross[1];
            const auto pc = fillet_detail::segment<T>(p0, p1, T(0), T(1));
            const auto curve = std::make_shared<CurveOnSurface<T, 3>>(pc, m.face(f).surface);
            const auto e = make_edge(m, std::shared_ptr<Curve<T, 3>>{curve}, T(0), T(1), tol);
            if (!e)
                refuse_split("that cannot be cut halfway between its edges with the middle face");
            const auto ends = std::array{curve->value(T(0)), curve->value(T(1))};
            const std::array<FaceCut<T>, 1> cuts{FaceCut<T>{*e, pc}};
            const auto sp = split_face(m, f, std::span<const FaceCut<T>>{cuts}, tol);
            if (!sp || sp->faces.size() != 2)
                refuse_split("that cannot be cut halfway between its edges with the middle face");
            // the piece along the guide first
            auto holds = [&](FaceId g, EdgeId y) {
                for (auto w : m.face(g).wires)
                    for (const auto &ce : m.wire(w).coedges)
                        if (ce.edge == y)
                            return true;
                return false;
            };
            if (holds(sp->faces[0], q.guide[0]) && holds(sp->faces[1], q.guide[1]))
                return {{sp->faces[0], sp->faces[1]}, ends};
            if (holds(sp->faces[1], q.guide[0]) && holds(sp->faces[0], q.guide[1]))
                return {{sp->faces[1], sp->faces[0]}, ends};
            refuse_split("whose pieces, cut halfway, do not each hold an edge with the middle face");
        }

        /**
         * The two pieces of one face split by `split_between` merged again on the result r, the
         * edges split by the cut joined back. The pieces: the two faces of r on one surface object
         * (a copy shares the copy of a surface between its faces) that is the surface s of the
         * face given (the same point at the middle of the box b of that face).
         */
        template <std::floating_point T>
        void merge_pieces(Model<T> &m, SolidId r, const Surface<T, 3> &s, const std::array<T, 4> &b, const std::array<point<T, 3>, 2> &ends, T tol,
                          const std::string &op)
        {
            const auto sh = m.solid(r).outer;
            const T u = (b[0] + b[1]) / T(2), v = (b[2] + b[3]) / T(2);
            const auto p = s.value(u, v);
            std::map<const Surface<T, 3> *, std::vector<FaceUse>> by_surface;
            for (const auto &fu : m.shell(sh).faces)
                by_surface[m.face(fu.face).surface.get()].push_back(fu);
            std::vector<FaceUse> on;
            for (const auto &[x, fus] : by_surface)
                if (fus.size() == 2 && norm(x->value(u, v) - p) <= tol)
                    on = fus;
            if (on.size() != 2 || !merge_faces(m, on[0], on[1], tol))
                blend_detail::refuse<T>(op, "the pieces of the face on both sides cannot be merged again after the full round");
            // (the edges split by the cut only: at its ends, not elsewhere on the solid)
            std::vector<VertexId> at;
            for (auto v : explore<VertexId>(m, ShapeId{r}))
                if (std::ranges::any_of(ends, [&](const point<T, 3> &p) { return norm(m.vertex(v).pnt - p) <= T(10) * tol; }))
                    at.push_back(v);
            const auto faces = m.shell(sh).faces;
            join_edges(m, std::span<const FaceUse>{faces}, std::span<const VertexId>{at});
        }
        /// A chain of guides: the sets of faces given, the edges of the middle with the sides, the ends.
        template <std::floating_point T>
        struct Chain
        {
            std::array<std::vector<FaceId>, 3> f;  ///< F1, M, F2
            std::array<std::set<FaceId>, 3> set;   ///< the same
            std::vector<EdgeId> guide;             ///< the edges of M with F1, in the order of the chain
            std::vector<bool> along;               ///< whether each runs along the chain (from its v1 to its v2)
            std::vector<EdgeId> other;             ///< the edges of M with F2
            bool convex{};                         ///< M convex along the sides (the ball in the material)
            std::array<VertexId, 2> vertex;        ///< the vertices of the guide at the start and at the end of the chain
            /// the ends of the chain (its start, its end), each as the setup of the faces there:
            /// its run of edges of M (`ends[end_k[j]]`), end face, rounded end
            std::array<Setup<T>, 2> end;
            std::array<std::size_t, 2> end_k{};
            bool loop{};                           ///< the guide a chain without ends round a loop (PR 7b): no end, the last piece joined to the first
            bool swapped{};                        ///< the sides given swapped (the second closed along M, the first not: PR 7b)
        };

        /// The faces of the set s that use the edge e.
        template <std::floating_point T>
        auto users_in(const blend_detail::SolidView<T> &sv, EdgeId e, const std::set<FaceId> &s) -> std::vector<FaceId>
        {
            std::vector<FaceId> r;
            for (auto f : sv.users(e))
                if (s.contains(f) && !std::ranges::contains(r, f))
                    r.push_back(f);
            return r;
        }

        /**
         * The sets of faces given checked (file header of PR 7): each set joined tangentially; the
         * sets complete (`missing_faces`); the guide, the edges of the middle with the first side,
         * an open chain of tangent edges; the runs of edges of the middle at the two ends of the
         * chain and the faces there (`end_faces`). Refused: a chain round a loop, a face on both
         * sides, as `setup` otherwise.
         */
        template <std::floating_point T>
        auto chain_setup(const Model<T> &m, SolidId s, std::span<const FaceId> faces1, std::span<const FaceId> middle, std::span<const FaceId> faces2,
                         const FilletOptions<T> &o, const std::string &op) -> Chain<T>
        {
            using fillet_detail::refuse;
            const std::array<std::span<const FaceId>, 3> given{faces1, middle, faces2};
            check_given(m, s, given, o, op);
            const blend_detail::SolidView<T> sv{m, s};
            Chain<T> c;
            for (std::size_t k = 0; k < 3; ++k)
                for (auto g : given[k])
                    if (!c.set[k].contains(g))
                        c.f[k].push_back(g), c.set[k].insert(g);
            for (auto g : c.f[1])
                if (c.set[0].contains(g) || c.set[2].contains(g))
                    refuse<T>(BuildErrc::InvalidId, op, "a face given both as a side and as the middle face", {g});
            if (c.set[0] == c.set[2])
                blend_detail::refuse<T>(op,
                                        "the same faces given as both sides: faces1 and faces2 are the faces on either side of the middle; a face on "
                                        "both sides (a blade of one patch) in several faces is not handled: give one face on each side and one in the "
                                        "middle (unify_faces merges the faces that lie on one surface)",
                                        std::vector<ShapeId>(c.f[0].begin(), c.f[0].end()));
            for (auto g : c.f[0])
                if (c.set[2].contains(g))
                    blend_detail::refuse<T>(op,
                                            "the same face on both sides with sets of faces (not handled): give one face on each side and one in the "
                                            "middle (unify_faces merges the faces of the middle that lie on one surface)",
                                            {g});
            // each set joined tangentially (the sides as fillet_faces checks them)
            (void)face_blend_detail::sides(m, s, std::span<const FaceId>{c.f[0]}, std::span<const FaceId>{c.f[2]}, o, op);
            {
                std::set<FaceId> reached{c.f[1].front()};
                std::vector<FaceId> todo{c.f[1].front()};
                while (!todo.empty())
                {
                    const auto g = todo.back();
                    todo.pop_back();
                    for (auto wid : m.face(g).wires)
                        for (const auto &ce : m.wire(wid).coedges)
                            if (!m.edge(ce.edge).degenerate)
                                for (auto h : sv.users(ce.edge))
                                    if (h != g && c.set[1].contains(h) && !reached.contains(h) && face_blend_detail::smooth(m, sv, ce.edge, g, h, o.angular_tol))
                                        reached.insert(h), todo.push_back(h);
                }
                if (reached.size() != c.set[1].size())
                {
                    std::vector<ShapeId> apart;
                    for (auto g : c.f[1])
                        if (!reached.contains(g))
                            apart.push_back(g);
                    blend_detail::refuse<T>(op,
                                            "faces of the middle that are not joined tangentially (a ridge: no ball is tangent there); fillet the "
                                            "edges of the middle faces with the sides instead, at a radius under half the width",
                                            std::move(apart));
                }
            }
            check_sets(m, sv, c.set, o, op, false);
            // the guide and the other edges
            auto gs = blend_detail::common_edges(m, sv, std::array<std::set<FaceId>, 2>{c.set[1], c.set[0]});
            auto os = blend_detail::common_edges(m, sv, std::array<std::set<FaceId>, 2>{c.set[1], c.set[2]});
            if (gs.empty() || os.empty())
                refuse<T>(BuildErrc::InvalidId, op, "the middle has no edge with a side (the middle: the faces between the two sides, next to both)");
            // round a loop (PR 7b): the guide a chain without ends, as the edges of M with F2. A
            // guide of one closed edge (the first side closed by its seam along M, the end of a
            // tube): the loop starts at its vertex, on that seam, the seam a break of the pieces
            // there. The second side closed so, the first in faces: the sides swapped, the closed
            // one first (its seam then the start; elsewhere, not a break of the pieces)
            {
                auto closed = [&](const std::set<EdgeId> &es) { return std::ranges::any_of(es, [&](EdgeId e) { return m.edge(e).v1 == m.edge(e).v2; }); };
                if (closed(os) && !closed(gs))
                {
                    std::swap(c.f[0], c.f[2]);
                    std::swap(c.set[0], c.set[2]);
                    std::swap(gs, os);
                    c.swapped = true;
                }
                auto cycle = [&](const std::set<EdgeId> &es) {
                    std::map<VertexId, int> n;
                    for (auto e : es)
                        ++n[m.edge(e).v1], ++n[m.edge(e).v2];
                    return std::ranges::none_of(n, [](const auto &x) { return x.second == 1; });
                };
                const std::array<bool, 2> round{cycle(gs), cycle(os)};
                if (round[0] != round[1])
                    blend_detail::refuse<T>(op,
                                            "a middle whose edges with one side go round a loop, with the other side not (not handled); " +
                                                std::string(fillet_edges_instead),
                                            {c.f[1].front()});
                if (closed(os) && closed(gs))
                    blend_detail::refuse<T>(op,
                                            "a middle round a loop along closed edges with both sides, with sets of faces (not handled): give one face on "
                                            "each side and one in the middle; otherwise " +
                                                std::string(fillet_edges_instead),
                                            {c.f[1].front()});
                c.loop = round[0];
                // the first side closed by its seam on a surface that is not a primitive (a closed
                // B-spline: the prism of an ellipse), the other in faces: the contact of a piece is
                // read past its ends, here across that seam, where the surface has no parameters
                // (not handled; one face on each side is, PR 5): refused before the geometry
                // (it was refused there, saying that the loop did not start on the seam, code
                // review of PR 7b)
                if (closed(gs) && c.f[2].size() > 1 && std::ranges::any_of(c.f[0], [&](FaceId f) {
                        return !dynamic_cast<const ElementarySurface<T> *>(m.face(f).surface.get());
                    }))
                {
                    std::vector<ShapeId> named(c.f[0].begin(), c.f[0].end());
                    named.insert(named.end(), c.f[2].begin(), c.f[2].end());
                    blend_detail::refuse<T>(op,
                                            "a side closed by its seam on a surface that is not a primitive (a closed B-spline), the other side in several faces "
                                            "(not handled: the contacts are read past the seam where the pieces join): " +
                                                std::string(fillet_edges_instead),
                                            std::move(named));
                }
            }
            if (!c.loop)
                for (auto g : c.f[1])
                    if (m.face(g).wires.size() != 1)
                        blend_detail::refuse<T>(op, "a middle face with holes (not handled: split it)", {g});
            // the guide in order: an open chain
            std::map<VertexId, std::vector<EdgeId>> at;
            for (auto e : gs)
                at[m.edge(e).v1].push_back(e), at[m.edge(e).v2].push_back(e);
            std::vector<VertexId> tips;
            for (const auto &[v, es] : at)
            {
                if (es.size() > 2)
                    blend_detail::refuse<T>(op, "the edges of the middle with the first side branch (not handled); " + std::string(fillet_edges_instead), {v});
                if (es.size() == 1)
                    tips.push_back(v);
            }
            if (tips.size() != (c.loop ? 0u : 2u))
                blend_detail::refuse<T>(op, "the edges of the middle with the first side are not one chain (not handled); " + std::string(fillet_edges_instead), {c.f[1].front()});
            {
                // (round a loop: from the first vertex of the first edge of the guide, along it;
                // every vertex of the guide a joint, the start a convention, PR 7b)
                VertexId v = c.loop ? m.edge(*gs.begin()).v1 : tips[0];
                std::set<EdgeId> left{gs.begin(), gs.end()};
                while (!left.empty())
                {
                    const auto &es = at.at(v);
                    auto it = std::ranges::find_if(es, [&](EdgeId e) { return left.contains(e); });
                    if (c.loop && c.guide.empty())
                        it = std::ranges::find(es, *gs.begin());
                    if (it == es.end())
                        blend_detail::refuse<T>(op, "the edges of the middle with the first side are not one chain (not handled); " + std::string(fillet_edges_instead), {c.f[1].front()});
                    const auto &ed = m.edge(*it);
                    c.guide.push_back(*it);
                    c.along.push_back(ed.v1 == v);
                    left.erase(*it);
                    v = ed.v1 == v ? ed.v2 : ed.v1;
                }
                if (c.loop && v != m.edge(*gs.begin()).v1)
                    blend_detail::refuse<T>(op, "the edges of the middle with the first side are not one chain (not handled); " + std::string(fillet_edges_instead), {c.f[1].front()});
                if (!c.loop)
                    c.vertex = {tips[0], v};
            }
            c.other.assign(os.begin(), os.end());
            // an edge of the guide 100 tol long or shorter: breaks of the middle and of the first side
            // that near one another (the blends of edges of such a chain are refused the same way,
            // stage 4): refused, naming the faces of the middle and of the side there; a narrow face
            // of the first side alone (the middle whole there) is rounded as any other piece, the
            // result checked (`kept_within`)
            for (auto e : c.guide)
                if (const auto &ed = m.edge(e); norm(ed.curve->value(ed.u2) - ed.curve->value(ed.u1)) <= T(100) * o.tol)
                {
                    std::vector<ShapeId> faces;
                    for (const VertexId v : {ed.v1, ed.v2})
                        for (auto x : sv.edges_at(v))
                            for (auto g : sv.users(x))
                                if ((c.set[1].contains(g) || c.set[0].contains(g)) && !std::ranges::contains(faces, ShapeId{g}))
                                    faces.push_back(g);
                    if (std::ranges::count_if(faces, [&](ShapeId g) { return c.set[1].contains(std::get<FaceId>(g)); }) < 2)
                        continue;
                    blend_detail::refuse<T>(op,
                                            std::format("breaks of the middle and of the first side {:.3g} apart along their edge, within 100 tol (not handled): "
                                                        "merge the faces on either side of one of the breaks (unify_faces, faces on one surface), or move "
                                                        "it {:.3g} away at least",
                                                        norm(ed.curve->value(ed.u2) - ed.curve->value(ed.u1)), T(100) * o.tol),
                                            std::move(faces));
                }
            // the guide tangent at its vertices (a kink: no ball rolls round it)
            // (round a loop: the last edge with the first too)
            for (std::size_t i = 0; i + 1 < c.guide.size() + (c.loop ? 1u : 0u); ++i)
            {
                const std::size_t i2 = (i + 1) % c.guide.size();
                const auto &e1 = m.edge(c.guide[i]), &e2 = m.edge(c.guide[i2]);
                const auto d1 = fillet_detail::unit<T>(c.along[i] ? e1.curve->value(e1.u2, 1) : T(-1) * e1.curve->value(e1.u1, 1));
                const auto d2 = fillet_detail::unit<T>(c.along[i2] ? e2.curve->value(e2.u1, 1) : T(-1) * e2.curve->value(e2.u2, 1));
                if (!(norm(cross(d1, d2)) <= o.angular_tol && d1 * d2 > T(0)))
                    blend_detail::refuse<T>(op,
                                            "no ball touches the three faces where the guide kinks (the edges of the middle with the first side meet at an "
                                            "angle): round its kink first (fillet the edges of the sides there), or split the middle there",
                                            {c.guide[i], c.guide[i2]});
            }
            // the same side of the material along every edge of the middle with the sides
            {
                std::optional<bool> convex;
                for (const auto &es : {gs, os})
                    for (auto e : es)
                    {
                        const auto st = fillet_detail::setup(m, s, e, op);
                        if (convex && *convex != st.convex)
                            blend_detail::refuse<T>(op,
                                                    "a middle convex along a side and concave along the other (no ball touches the three faces on one side of them)",
                                                    {c.f[1].front()});
                        convex = st.convex;
                    }
                c.convex = *convex;
            }
            // the runs of edges of M at the ends of the chain: from a tip of the guide along the
            // edges of M with faces of no set, to a vertex of an other edge
            std::set<VertexId> on_other;
            for (auto e : os)
                on_other.insert(m.edge(e).v1), on_other.insert(m.edge(e).v2);
            std::set<EdgeId> rim;
            for (auto g : c.f[1])
                for (auto w : m.face(g).wires)
                    for (const auto &ce : m.wire(w).coedges)
                    {
                        if (gs.contains(ce.edge) || os.contains(ce.edge))
                            continue;
                        const auto us = sv.users(ce.edge);
                        if (std::ranges::all_of(us, [&](FaceId h) { return c.set[1].contains(h); }) && !m.edge(ce.edge).degenerate)
                            continue; // (between two faces of the middle)
                        rim.insert(ce.edge);
                    }
            std::set<EdgeId> used;
            // (round a loop: no end, M meeting the sides only)
            for (std::size_t j = 0; j < (c.loop ? 0u : 2u); ++j)
            {
                VertexId v = c.vertex[j];
                std::vector<EdgeId> run;
                for (int guard = 0; guard < 1000 && !(on_other.contains(v) && !run.empty() && !m.edge(run.back()).degenerate); ++guard)
                {
                    // (a degenerate edge at v first: a point of M where the sides meet)
                    std::optional<EdgeId> next;
                    for (auto e : rim)
                        if (!used.contains(e) && (m.edge(e).v1 == v || m.edge(e).v2 == v) && (!next || m.edge(e).degenerate))
                            next = e;
                    if (!next)
                        break;
                    run.push_back(*next);
                    used.insert(*next);
                    v = m.edge(*next).v1 == v ? m.edge(*next).v2 : m.edge(*next).v1;
                }
                if (run.empty() || std::ranges::all_of(run, [&](EdgeId e) { return m.edge(e).degenerate; }))
                    blend_detail::refuse<T>(op, "a middle narrowing to a point (its sides meet at an end of it: not handled; fillet_faces takes such a face)",
                                            {c.f[1].front()});
                if (!on_other.contains(v))
                    blend_detail::refuse<T>(op, "an end of the middle that does not join its edges with the sides (not handled); " + std::string(fillet_edges_instead), {c.f[1].front()});
                // the setup of the faces at that end, for `end_faces`
                Setup<T> &q = c.end[j];
                const auto &ge = m.edge(c.guide[j == 0 ? 0 : c.guide.size() - 1]);
                q.guide[0] = c.guide[j == 0 ? 0 : c.guide.size() - 1];
                EdgeId oe;
                for (auto e : os)
                    if (m.edge(e).v1 == v || m.edge(e).v2 == v)
                        oe = e;
                q.guide[1] = oe;
                q.f = {users_in(sv, q.guide[0], c.set[0]).front(), users_in(sv, q.guide[0], c.set[1]).front(), users_in(sv, oe, c.set[2]).front()};
                q.convex = c.convex;
                c.end_k[j] = ge.v1 == c.vertex[j] ? 0 : 1;
                q.ends[c.end_k[j]] = run;
                end_faces(m, sv, q, c.set[1], o, op, c.end_k[j]);
            }
            for (auto e : rim)
                if (!used.contains(e))
                    blend_detail::refuse<T>(op, "a middle meeting a face other than the sides along its length (not handled); " + std::string(fillet_edges_instead), {e});
            return c;
        }

        /// A piece of a chain of guides: its guide edge (index in the chain), its range on it, its faces F1, M, F2.
        template <std::floating_point T>
        struct Piece
        {
            std::size_t i{};
            T ta{}, tb{};
            std::array<FaceId, 3> f;
        };

        /**
         * The point of the other edges of the chain c in the plane through p across te (the
         * nearest where several cross it), with its edge; none where none crosses it.
         */
        template <std::floating_point T>
        auto across_other(const Model<T> &m, std::span<const EdgeId> other, const point<T, 3> &p, const point<T, 3> &te) -> std::optional<std::pair<point<T, 3>, EdgeId>>
        {
            std::optional<std::pair<point<T, 3>, EdgeId>> best;
            T gap = std::numeric_limits<T>::infinity();
            for (auto e : other)
            {
                const auto &ed = m.edge(e);
                auto h = [&](T u) { return (ed.curve->value(u) - p) * te; };
                constexpr int n = 64;
                for (int i = 0; i < n; ++i)
                {
                    T u0 = ed.u1 + (ed.u2 - ed.u1) * T(i) / T(n), u1 = ed.u1 + (ed.u2 - ed.u1) * T(i + 1) / T(n);
                    T h0 = h(u0);
                    const T h1 = h(u1);
                    if (h0 * h1 > T(0))
                        continue;
                    for (int j = 0; j < 60 && h0 != T(0); ++j)
                    {
                        const T um = (u0 + u1) / T(2), hm = h(um);
                        if (h0 * hm <= T(0))
                            u1 = um;
                        else
                            u0 = um, h0 = hm;
                    }
                    const auto x = ed.curve->value(h0 == T(0) ? u0 : (u0 + u1) / T(2));
                    if (const T d = norm(x - p); d < gap)
                        gap = d, best = std::pair{x, e};
                }
            }
            return best;
        }

        /**
         * The face f seen as a side along the edge ed that is not one of its edges (a face of a
         * set holding a contact where the guide runs along another face of the set): the edge
         * projected on the surface of f continued by `reach`, the side running away from the edge
         * as `ref`, the face of the same set along the edge.
         */
        template <std::floating_point T>
        auto side_along(const Model<T> &m, const blend_detail::SolidView<T> &sv, FaceId f, const Edge<T> &ed, const fillet_detail::Side<T> &ref, T reach, T tol)
            -> fillet_detail::Side<T>
        {
            const auto ex = thick_detail::extended_surface(m.face(f).surface, classify_detail::face_uv_box(m, f), reach, tol);
            points_vector<T, 2> pts;
            std::vector<T> ts;
            std::optional<point<T, 2>> prev;
            constexpr int n = 32;
            for (int i = 0; i <= n; ++i)
            {
                const T t = i == n ? ed.u2 : ed.u1 + (ed.u2 - ed.u1) * T(i) / T(n);
                const auto p = ed.curve->value(t);
                const auto y = prev ? extrema_surf_pnt(*ex.surface, p, (*prev)[0], (*prev)[1], tol / T(100))
                                    : extrema_surf_pnt(*ex.surface, p, tol / T(100), std::array<std::size_t, 2>{20, 20});
                prev = point<T, 2>{y[0], y[1]};
                pts.push_back(*prev);
                ts.push_back(t);
            }
            fillet_detail::Side<T> sd{f, sv.orient(f), ex.surface, std::make_shared<BSCurve<T, 2>>(interpolate(pts, ts, 3)), true};
            const T tm = (ed.u1 + ed.u2) / T(2);
            const auto te = fillet_detail::unit<T>(ed.curve->value(tm, 1));
            if (away(sd, tm, te) * away(ref, tm, te) < T(0))
                sd.forward = false;
            return sd;
        }

        /**
         * The setup of the piece p of the chain c (its faces as single faces of `geometry`) and
         * its range: the guide its guide edge; the other edge the edge of M with F2 crossed by the
         * plane of the station in the middle of the piece (one of its face F2 first); each side
         * the face along its edge, or seen so (`side_along`); the end faces at the ends of the
         * chain.
         */
        template <std::floating_point T>
        auto piece_setup(const Model<T> &m, SolidId s, const blend_detail::SolidView<T> &sv, const Chain<T> &c, const Piece<T> &p, const FilletOptions<T> &o,
                         const std::string &op) -> std::pair<Setup<T>, Range<T>>
        {
            Setup<T> q;
            q.f = p.f;
            q.guide[0] = c.guide[p.i];
            const auto &ed = m.edge(q.guide[0]);
            const T tm = (p.ta + p.tb) / T(2);
            const auto pm = ed.curve->value(tm), te = fillet_detail::unit<T>(ed.curve->value(tm, 1));
            // the other edge: of F2 first, crossed by the plane of the station (nearest)
            {
                std::optional<EdgeId> best;
                T gap = std::numeric_limits<T>::infinity();
                for (int pass = 0; pass < 2 && !best; ++pass)
                    for (auto e : c.other)
                    {
                        if (pass == 0 && !std::ranges::contains(sv.users(e), p.f[2]))
                            continue;
                        if (const auto x = across_other(m, std::span<const EdgeId>{&e, 1}, pm, te); x && norm(x->first - pm) < gap)
                            gap = norm(x->first - pm), best = e;
                    }
                if (!best)
                    for (auto e : c.other)
                        if (std::ranges::contains(sv.users(e), p.f[2]))
                            best = e;
                if (!best)
                    blend_detail::refuse<T>(op, "a face of the second side that meets no face of the middle (not handled); " + std::string(fillet_edges_instead), {p.f[2]});
                q.guide[1] = *best;
            }
            const auto &ed2 = m.edge(q.guide[1]);
            const T width = fillet_detail::edge_point(ed2, pm)[1];
            const T reach = T(4) * width + T(4) * o.extension * width + o.tol;
            const auto st0 = fillet_detail::setup(m, s, q.guide[0], std::string(op));
            const auto st2 = fillet_detail::setup(m, s, q.guide[1], std::string(op));
            auto role = [&](const fillet_detail::EdgeSetup<T> &st, const std::set<FaceId> &set) -> const fillet_detail::Side<T> & {
                return set.contains(st.sides[0].face) ? st.sides[0] : st.sides[1];
            };
            auto side = [&](const fillet_detail::EdgeSetup<T> &st, const std::set<FaceId> &set, FaceId f, const Edge<T> &e) {
                for (const auto &sd : st.sides)
                    if (sd.face == f)
                        return sd;
                return side_along(m, sv, f, e, role(st, set), reach, o.tol);
            };
            q.side[0] = side(st0, c.set[0], p.f[0], ed);
            q.side[1] = side(st0, c.set[1], p.f[1], ed);
            q.side[2] = side(st2, c.set[2], p.f[2], ed2);
            q.convex = c.convex;
            {
                const auto x = fillet_detail::edge_point(ed2, pm)[0];
                q.same = ed2.curve->value(x, 1) * te > T(0);
            }
            Range<T> r{p.ta, p.tb, {}, false};
            const T eps = T(1e-12) * (T(1) + std::abs(ed.u2 - ed.u1));
            for (std::size_t k = 0; k < 2; ++k)
            {
                const bool at_end = k == 0 ? p.ta <= ed.u1 + eps : p.tb >= ed.u2 - eps;
                const VertexId v = k == 0 ? ed.v1 : ed.v2;
                for (std::size_t j = 0; j < (c.loop ? 0u : 2u); ++j)
                    if (at_end && v == c.vertex[j] && q.guide[0] == c.end[j].guide[0])
                    {
                        // (a guide of one edge: its two ends, each its own)
                        if (c.guide.size() == 1 && c.end_k[j] != k)
                            continue;
                        const auto &qe = c.end[j];
                        const auto ke = c.end_k[j];
                        r.chain_end[k] = true;
                        r.which[k] = j;
                        q.ends[k] = qe.ends[ke];
                        q.end_face[k] = qe.end_face[ke];
                        q.end_faces[k] = qe.end_faces[ke];
                        q.cap[k] = qe.cap[ke];
                        q.near[k] = qe.near[ke];
                    }
            }
            return {q, r};
        }

        /// Whether the face f holds the point p (within 10 tol of its surface, not out of it by more than tol: breaks of two sets
        /// within tol of each other one place; the result checked, `kept_within`).
        template <std::floating_point T>
        bool holds(const Model<T> &m, FaceId f, const point<T, 3> &p, T tol)
        {
            const auto &srf = *m.face(f).surface;
            const auto y = extrema_surf_pnt(srf, p, tol / T(100), std::array<std::size_t, 2>{10, 10});
            if (!(y[2] <= T(10) * tol))
                return false;
            const auto per = fillet_detail::periods_of(srf, tol);
            return classify(m, f, fillet_detail::into_face(per, classify_detail::face_uv_box(m, f), point<T, 2>{y[0], y[1]}), tol) != Location::Out;
        }

        /**
         * The side of the point p from the edge e of the face f: its distance from the curve of e,
         * positive toward the inside of f (the face on the left of its co-edge, seen from its
         * outward normal), negative outside. Not the tolerance of the edge (`classify`): the
         * station where a contact crosses the edge, to the precision of the station.
         */
        template <std::floating_point T>
        auto inward(const Model<T> &m, const blend_detail::SolidView<T> &sv, FaceId f, EdgeId e, const point<T, 3> &p) -> T
        {
            const auto &ed = m.edge(e);
            const auto [u, d] = fillet_detail::edge_point(ed, p);
            const auto q = ed.curve->value(u);
            for (auto w : m.face(f).wires)
                for (const auto &ce : m.wire(w).coedges)
                    if (ce.edge == e && ce.pcurve)
                    {
                        const auto n = sv.outward(f, *m.face(f).surface, ce.pcurve->value(u));
                        const auto dir = (ce.orient == Orientation::Forward ? T(1) : T(-1)) * ed.curve->value(u, 1);
                        return (p - q) * fillet_detail::unit<T>(cross(n, dir));
                    }
            return d;
        }

        /// Whether `unify_faces` merges faces of the sets `which` of the solid s (tried on a copy of m):
        /// the advice to merge them given only then (code review of PR 7). The whole model is
        /// copied (a copy of the solid alone would be made in m, then erased): on a refusal only,
        /// after a stop point.
        template <std::floating_point T>
        bool unify_merges(const Model<T> &m, SolidId s, const std::array<std::set<FaceId>, 3> &set, std::initializer_list<std::size_t> which, T tol)
        {
            Model<T> trial = m;
            for (auto k : which)
            {
                std::vector<FaceUse> uses;
                for (const auto &fu : trial.shell(trial.solid(s).outer).faces)
                    if (set[k].contains(fu.face))
                        uses.push_back(fu);
                if (uses.size() > 1 && unify_faces(trial, uses, tol).faces_merged > 0)
                    return true;
            }
            return false;
        }

        /**
         * The pieces of the chain c (file header of PR 7): each edge of the guide first, its faces
         * those along it (F2 the face of the other edge its middle station crosses); then each
         * piece marched and its contacts followed: where a contact leaves its face for another
         * face of its set (across an edge of the set), the piece is cut there (bisected), the
         * part beyond with that face; again until no piece changes. A contact in no face of its
         * set stays (the checks of `geometry` refuse it).
         */
        template <std::floating_point T>
        auto pieces_of(const Model<T> &m, SolidId s, const Chain<T> &c, const FilletOptions<T> &o, const std::string &op) -> std::vector<Piece<T>>
        {
            const blend_detail::SolidView<T> sv{m, s};
            const T tol = o.tol;
            std::vector<Piece<T>> ps;
            for (std::size_t i = 0; i < c.guide.size(); ++i)
            {
                const auto &ed = m.edge(c.guide[i]);
                Piece<T> p{i, ed.u1, ed.u2, {users_in(sv, c.guide[i], c.set[0]).front(), users_in(sv, c.guide[i], c.set[1]).front(), FaceId{}}};
                const T tm = (ed.u1 + ed.u2) / T(2);
                const auto x = across_other(m, std::span<const EdgeId>{c.other}, ed.curve->value(tm), fillet_detail::unit<T>(ed.curve->value(tm, 1)));
                const auto e2 = x ? x->second : c.other.front();
                p.f[2] = users_in(sv, e2, c.set[2]).front();
                ps.push_back(p);
            }
            std::vector<ShapeId> unsettled;
            for (int round = 0; round < 8; ++round)
            {
                bool changed = false;
                std::vector<Piece<T>> next;
                for (const auto &p : ps)
                {
                    auto [q, r] = piece_setup(m, s, sv, c, p, o, op);
                    r.march_only = true;
                    const auto &ed = m.edge(q.guide[0]);
                    std::vector<Piece<T>> cut;
                    (void)geometry<T>(m, q, o, op, nullptr, nullptr, &r, [&](const std::function<Ball<T>(T)> &ball, T, T) {
                        // whether the faces of the piece hold its contacts at t (each contact on
                        // the support of its face, continued past it: past the edge where it
                        // leaves the face, it is not on the next face, only near it)
                        auto inside = [&](T t) {
                            const auto bl = ball(t);
                            std::array<bool, 3> in{};
                            for (std::size_t k = 0; k < 3; ++k)
                                in[k] = holds(m, p.f[k], bl.p[k], tol);
                            return in;
                        };
                        // the face of the set k beyond the face of the piece where its contact
                        // crosses the boundary of it at t: across the edge nearest the contact
                        auto beyond = [&](std::size_t k, T t) {
                            const auto bl = ball(t);
                            const auto e = fillet_detail::nearest_edge(m, p.f[k], EdgeId{}, bl.p[k]);
                            if (e)
                                for (auto g : sv.users(*e))
                                    if (g != p.f[k] && c.set[k].contains(g))
                                        return g;
                            return p.f[k];
                        };
                        constexpr int n = 32;
                        std::vector<T> ts;
                        std::vector<std::array<bool, 3>> ins;
                        for (int i = 0; i <= n; ++i)
                        {
                            ts.push_back(i == n ? p.tb : p.ta + (p.tb - p.ta) * T(i) / T(n));
                            ins.push_back(inside(ts.back()));
                        }
                        // (a change within tol in space of an end of the piece: none)
                        auto at_start = [&](T t) { return norm(ed.curve->value(t) - ed.curve->value(p.ta)) <= tol; };
                        auto at_end = [&](T t) { return norm(ed.curve->value(t) - ed.curve->value(p.tb)) <= tol; };
                        // the pieces: where a contact leaves its face or comes into it (bisected),
                        // the face beyond the edge it crosses there
                        T start = p.ta;
                        auto faces = p.f;
                        auto cur = ins.front();
                        for (int i = 1; i <= n; ++i)
                        {
                            if (ins[std::size_t(i)] == cur)
                                continue;
                            T lo = ts[std::size_t(i - 1)], hi = ts[std::size_t(i)];
                            // (to the station where the contact crosses the edge, within the
                            // tolerance of the contact over a thousand: the boundary of the face)
                            auto tight = [&](T t) {
                                const auto bl = ball(t);
                                std::array<bool, 3> in{};
                                for (std::size_t k = 0; k < 3; ++k)
                                    in[k] = cur[k] == ins[std::size_t(i)][k] ? cur[k] : holds(m, p.f[k], bl.p[k], tol / T(1000));
                                return in;
                            };
                            for (int j = 0; j < 60 && hi - lo > T(1e-14) * (T(1) + std::abs(p.tb - p.ta)); ++j)
                            {
                                const T mid = (lo + hi) / T(2);
                                (tight(mid) == cur ? lo : hi) = mid;
                            }
                            // (then on the side of the contact from the edge it crosses: `classify`
                            // is within the tolerance of that edge, 1e-6 for the edge of a cut,
                            // not tol / 1000; code review of PR 7)
                            {
                                const T a0 = ts[std::size_t(i - 1)], b0 = ts[std::size_t(i)];
                                T first = b0;
                                for (std::size_t k = 0; k < 3; ++k)
                                {
                                    if (cur[k] == ins[std::size_t(i)][k])
                                        continue;
                                    // (the edge crossed: nearest the contact where it is out of the face)
                                    const T out = cur[k] ? b0 : a0;
                                    const auto e = fillet_detail::nearest_edge(m, p.f[k], EdgeId{}, ball(out).p[k]);
                                    if (!e)
                                        continue;
                                    auto side = [&](T t) { return inward(m, sv, p.f[k], *e, ball(t).p[k]); };
                                    T l = a0, h = b0, sl = side(l);
                                    if (!(sl * side(h) < T(0)))
                                        continue;
                                    for (int j = 0; j < 80 && h - l > T(1e-15) * (T(1) + std::abs(p.tb - p.ta)); ++j)
                                    {
                                        const T mid = (l + h) / T(2), sm = side(mid);
                                        if (sm * sl > T(0))
                                            l = mid, sl = sm;
                                        else
                                            h = mid;
                                    }
                                    first = std::min(first, (l + h) / T(2));
                                }
                                if (first < b0)
                                    lo = hi = first;
                            }
                            const T x = (lo + hi) / T(2);
                            const auto now = ins[std::size_t(i)];
                            std::array<FaceId, 3> before = faces, after = p.f;
                            for (std::size_t k = 0; k < 3; ++k)
                            {
                                if (!cur[k] && now[k])
                                    before[k] = beyond(k, x); // (out before x, in after: the face before)
                                if (cur[k] && !now[k])
                                    after[k] = beyond(k, x);
                                if (!cur[k] && !now[k])
                                    after[k] = faces[k];
                            }
                            cur = now;
                            if (at_start(x))
                            {
                                faces = after;
                                continue;
                            }
                            if (at_end(x))
                                break;
                            cut.push_back({p.i, start, x, before});
                            start = x;
                            faces = after;
                        }
                        // (out of its face at the start: the face before where it comes in)
                        cut.push_back({p.i, start, p.tb, faces});
                        // (a contact out of its face over the whole piece: the face beyond the edge
                        // nearest its middle, if it is out at both ends)
                        for (auto &x : cut)
                        {
                            const auto in = inside((x.ta + x.tb) / T(2));
                            for (std::size_t k = 0; k < 3; ++k)
                                if (!in[k] && x.f[k] == p.f[k])
                                    x.f[k] = beyond(k, (x.ta + x.tb) / T(2));
                        }
                    });
                    if (cut.size() != 1 || cut.front().f != p.f)
                        changed = true;
                    // (pieces next to each other with the same faces: one)
                    for (auto &x : cut)
                        if (!next.empty() && next.back().i == x.i && next.back().f == x.f)
                            next.back().tb = x.tb;
                        else
                            next.push_back(x);
                }
                // (the same pieces as before, cut and joined again: settled)
                changed = changed && !std::ranges::equal(ps, next, [](const Piece<T> &x, const Piece<T> &y) {
                    return x.i == y.i && x.ta == y.ta && x.tb == y.tb && x.f == y.f;
                });
                // (the faces of the sides the pieces changed to, for the refusal of a march not settled)
                if (changed)
                {
                    unsettled.clear();
                    for (const auto &x : next)
                        for (std::size_t k : {std::size_t{0}, std::size_t{2}})
                            if (!std::ranges::contains(unsettled, ShapeId{x.f[k]}) &&
                                std::ranges::none_of(ps, [&](const Piece<T> &y) { return y.i == x.i && y.f[k] == x.f[k] && y.ta == x.ta && y.tb == x.tb; }))
                                unsettled.push_back(x.f[k]);
                }
                ps = std::move(next);
                if (!changed)
                {
                    // (in the order of the chain: along each edge as the chain runs)
                    std::ranges::stable_sort(ps, [&](const Piece<T> &x, const Piece<T> &y) {
                        if (x.i != y.i)
                            return x.i < y.i;
                        return c.along[x.i] ? x.ta < y.ta : x.ta > y.ta;
                    });
                    return ps;
                }
            }
            // (unify_faces advised only where it merges faces of a side: tried on a copy, code
            // review of PR 7)
            detail::stop_point(o.stop, op);
            const bool merges = unify_merges(m, s, c.set, {0, 2}, o.tol);
            blend_detail::refuse<T>(op,
                                    "the contacts of the full round pass from face to face in a way not settled (a face of a side the contact "
                                    "leaves and comes back to, a cut that curves near the contact: not handled): " +
                                        std::string(merges ? "merge the faces of the side named (unify_faces, faces on one surface); otherwise " : "") +
                                        std::string(fillet_edges_instead),
                                    unsettled.empty() ? std::vector<ShapeId>{c.f[1].front()} : unsettled);
        }

        /**
         * The copy ns of the solid reduced for the pieces ps of the chain c (file header of PR 7):
         * the guide edges split where the pieces meet; on each face of a side, its run of edges
         * along the middle replaced by the pieces of the guide whose contact it holds (the other
         * edges of M in F2, as `collapse` does for one face; a piece of the guide passing to the
         * next face of the first side where its contact does); each edge between two faces of a
         * side put, at its end on the middle, on the vertex where the contacts pass from one to
         * the other; the faces of the middle taken out, its edges at the ends reduced to the
         * vertices of the guide. `sub`: the copy edges of the pieces, in order. The copy has the
         * topology the blends of the pieces need, its geometry near the guide not that of a
         * solid (as `collapse`).
         */
        template <std::floating_point T>
        auto reduce(Model<T> &m, SolidId ns, detail::ShapeCopier<T> &copier, const Chain<T> &c, const std::vector<Piece<T>> &ps, T tol, const std::string &op)
            -> std::vector<EdgeId>
        {
            const blend_detail::SolidView<T> sv0{m, ns};
            // the copies of the guide edges split where the pieces meet
            std::vector<EdgeId> sub(ps.size());
            std::vector<std::array<VertexId, 2>> ends(ps.size()); // (the vertices of each piece at ta, tb)
            for (std::size_t i = 0; i < c.guide.size(); ++i)
            {
                EdgeId e = copier.copy(c.guide[i]);
                std::vector<std::size_t> mine;
                for (std::size_t j = 0; j < ps.size(); ++j)
                    if (ps[j].i == i)
                        mine.push_back(j);
                std::ranges::sort(mine, {}, [&](std::size_t j) { return ps[j].ta; });
                for (std::size_t n = 0; n < mine.size(); ++n)
                {
                    const auto &p = ps[mine[n]];
                    if (n + 1 < mine.size())
                    {
                        const auto r = split_edge(m, e, p.tb);
                        if (!r)
                            blend_detail::refuse<T>(op, "an edge of the middle with the first side that cannot be split where the contacts pass to other faces; " + std::string(fillet_edges_instead),
                                                    {c.guide[i]});
                        sub[mine[n]] = r->first;
                        e = r->second;
                    }
                    else
                        sub[mine[n]] = e;
                }
            }
            for (std::size_t j = 0; j < ps.size(); ++j)
                ends[j] = {m.edge(sub[j]).v1, m.edge(sub[j]).v2};
            // the chain order and direction of each piece, and the vertex between two pieces
            auto along = [&](std::size_t j) { return bool(c.along[ps[j].i]); };
            // (the vertex where piece j ends along the chain)
            auto end_vertex = [&](std::size_t j) { return along(j) ? ends[j][1] : ends[j][0]; };
            const blend_detail::SolidView<T> sv{m, ns};
            std::set<EdgeId> subs(sub.begin(), sub.end());
            std::set<EdgeId> others;
            for (auto e : c.other)
                others.insert(copier.copy(e));
            const std::vector<EdgeId> others_copied(others.begin(), others.end());
            std::array<std::set<FaceId>, 3> cset;
            for (std::size_t k = 0; k < 3; ++k)
                for (auto g : c.f[k])
                    cset[k].insert(copier.copy(g));
            // the faces of the sides: along the middle without a contact (a band narrower than the
            // ball), or holding a contact away from the middle (the contact passing onto a face and
            // back): refused, all named (code review of PR 7)
            {
                std::vector<ShapeId> along, away;
                for (std::size_t k : {std::size_t{0}, std::size_t{2}})
                    for (auto g : cset[k])
                    {
                        const auto &border = k == 0 ? subs : others;
                        const bool holds_one = std::ranges::any_of(ps, [&](const Piece<T> &p) { return copier.copy(p.f[k]) == g; });
                        const bool reaches = std::ranges::any_of(m.face(g).wires, [&](WireId w) {
                            return std::ranges::any_of(m.wire(w).coedges, [&](const CoEdge<T> &ce) { return border.contains(ce.edge); });
                        });
                        if (reaches && !holds_one)
                            along.push_back(g);
                        if (!reaches && holds_one)
                            away.push_back(g);
                    }
                const std::string what = "merge it with the faces of the side next to it (unify_faces, faces on one surface); otherwise " +
                                         std::string(fillet_edges_instead);
                if (!along.empty())
                {
                    along.insert(along.end(), away.begin(), away.end());
                    blend_detail::refuse<T>(op, "a face of a side along the middle that holds no contact (narrower than the ball: not handled): " + what,
                                            std::move(along));
                }
                if (!away.empty())
                    blend_detail::refuse<T>(op, "a face of a side that holds a contact without reaching the middle (not handled): " + what, std::move(away));
            }
            // the faces of the sides: the edges between two faces of a side, put on the vertex where
            // the contacts pass from one to the other
            std::map<VertexId, VertexId> to;
            for (std::size_t k : {std::size_t{0}, std::size_t{2}})
            {
                std::set<EdgeId> inner;
                for (auto g : cset[k])
                    for (auto w : m.face(g).wires)
                        for (const auto &ce : m.wire(w).coedges)
                            if (const auto us = sv.users(ce.edge); us.size() == 2 && us[0] != us[1] && cset[k].contains(us[0]) && cset[k].contains(us[1]))
                                inner.insert(ce.edge);
                const auto &border = k == 0 ? subs : others;
                for (auto e : inner)
                {
                    auto &ed = m.edge(e);
                    const auto us = sv.users(e);
                    for (VertexId *v : {&ed.v1, &ed.v2})
                    {
                        // (its end on the middle: on an edge of the border)
                        const bool on = std::ranges::any_of(border, [&](EdgeId b) { return m.edge(b).v1 == *v || m.edge(b).v2 == *v; });
                        if (!on)
                            continue;
                        std::optional<VertexId> w;
                        // (round a loop: the last piece with the first too)
                        for (std::size_t j = 0; j + 1 < ps.size() + (c.loop ? 1u : 0u); ++j)
                        {
                            const FaceId a = copier.copy(ps[j].f[k]), b = copier.copy(ps[(j + 1) % ps.size()].f[k]);
                            if (a != b && ((a == us[0] && b == us[1]) || (a == us[1] && b == us[0])))
                                w = end_vertex(j);
                        }
                        if (!w)
                            blend_detail::refuse<T>(op, "the contacts do not pass from face to face of a side across their edge (not handled); " + std::string(fillet_edges_instead), {e});
                        *v = *w;
                    }
                }
            }
            // the runs of the faces of the sides along the middle replaced by the pieces of the guide
            // whose contact they hold
            for (std::size_t k : {std::size_t{0}, std::size_t{2}})
                for (auto g : cset[k])
                {
                    const auto &border = k == 0 ? subs : others;
                    std::vector<std::size_t> mine;
                    for (std::size_t j = 0; j < ps.size(); ++j)
                        if (copier.copy(ps[j].f[k]) == g)
                            mine.push_back(j);
                    for (auto wid : m.face(g).wires)
                    {
                        auto cs = m.wire(wid).coedges;
                        const std::size_t n = cs.size();
                        std::vector<bool> in(n);
                        for (std::size_t i = 0; i < n; ++i)
                            in[i] = border.contains(cs[i].edge);
                        if (std::ranges::none_of(in, std::identity{}))
                            continue;

                        // (rotated so that the run does not wrap round: it starts at r0)
                        std::size_t r0 = 0;
                        while (r0 < n && !(in[r0] && !in[(r0 + n - 1) % n]))
                            ++r0;
                        // (round a loop, a wire all along the middle: the top of a plate whose rim is
                        // the middle; all its edges replaced, PR 7b)
                        if (r0 == n && c.loop && std::ranges::all_of(in, std::identity{}))
                            r0 = 0;
                        else if (r0 == n)
                            blend_detail::refuse<T>(op, "a face of a side all along the middle (not handled); " + std::string(fillet_edges_instead), {c.f[1].front()});
                        std::rotate(cs.begin(), cs.begin() + std::ptrdiff_t(r0), cs.end());
                        std::rotate(in.begin(), in.begin() + std::ptrdiff_t(r0), in.end());
                        std::size_t len = 0;
                        while (len < n && in[len])
                            ++len;
                        if (std::any_of(in.begin() + std::ptrdiff_t(len), in.end(), [](bool b) { return b; }))
                            blend_detail::refuse<T>(op, "a face of a side meeting the middle along edges apart (not handled); " + std::string(fillet_edges_instead), {c.f[1].front()});
                        // the direction of the run along the chain: that of its first co-edge
                        bool forward;
                        {
                            const auto &ce = cs.front();
                            const auto &ex = m.edge(ce.edge);
                            const auto d = (ce.orient == Orientation::Forward ? T(1) : T(-1)) * ex.curve->value((ex.u1 + ex.u2) / T(2), 1);
                            // (the chain at that place: the piece of the guide nearest)
                            const auto p = ex.curve->value((ex.u1 + ex.u2) / T(2));
                            std::size_t jb = 0;
                            T gap = std::numeric_limits<T>::infinity(), tb = 0;
                            for (std::size_t j = 0; j < ps.size(); ++j)
                            {
                                const auto &es = m.edge(sub[j]);
                                const auto y = fillet_detail::edge_point(es, p);
                                if (y[1] < gap)
                                    gap = y[1], jb = j, tb = y[0];
                            }
                            const auto &es = m.edge(sub[jb]);
                            const auto dc = (along(jb) ? T(1) : T(-1)) * es.curve->value(tb, 1);
                            forward = d * dc > T(0);
                        }
                        std::vector<std::size_t> order = mine;
                        std::ranges::sort(order);
                        // (round a loop: the pieces of a face across the start of the chain, from the
                        // first after the gap in their order)
                        // (one run of pieces per face, as its edges with the middle are one run,
                        // refused otherwise above: one gap at most; two would be a face meeting the
                        // middle along edges apart, refused the same way, code review of PR 7b)
                        if (c.loop && !order.empty())
                        {
                            std::size_t gaps = 0, at = 0;
                            for (std::size_t i = 0; i + 1 < order.size(); ++i)
                                if (order[i + 1] != order[i] + 1)
                                    ++gaps, at = i + 1;
                            if (gaps > 1)
                                blend_detail::refuse<T>(op, "a face of a side meeting the middle along edges apart (not handled); " + std::string(fillet_edges_instead),
                                                        {c.f[1].front()});
                            if (gaps == 1)
                                std::rotate(order.begin(), order.begin() + std::ptrdiff_t(at), order.end());
                        }
                        if (!forward)
                            std::ranges::reverse(order);
                        std::vector<CoEdge<T>> run;
                        for (auto j : order)
                        {
                            const auto e = sub[j];
                            const bool fwd = along(j) == forward;
                            std::shared_ptr<Curve<T, 2>> pc;
                            if (k == 0)
                                for (std::size_t i = 0; i < len; ++i)
                                    if (cs[i].edge == e)
                                        pc = cs[i].pcurve;
                            if (!pc)
                            {
                                // its pcurve: the points of the border across the guide (F2: the
                                // other edges in the planes of the stations; F1: the guide), on
                                // the surface of the face, within its bounds
                                const auto &es = m.edge(e);
                                const auto &srf = *m.face(g).surface;
                                points_vector<T, 2> pts;
                                std::vector<T> ts;
                                std::optional<point<T, 2>> prev;
                                constexpr int np = 16;
                                for (int i = 0; i <= np; ++i)
                                {
                                    const T t = i == np ? es.u2 : es.u1 + (es.u2 - es.u1) * T(i) / T(np);
                                    auto x = es.curve->value(t);
                                    if (k == 2)
                                        if (const auto y = across_other(m, std::span<const EdgeId>{others_copied}, x, fillet_detail::unit<T>(es.curve->value(t, 1))))
                                            x = y->first;
                                    const auto y = prev ? extrema_surf_pnt(srf, x, (*prev)[0], (*prev)[1], tol / T(100))
                                                        : extrema_surf_pnt(srf, x, tol / T(100), std::array<std::size_t, 2>{20, 20});
                                    prev = point<T, 2>{y[0], y[1]};
                                    pts.push_back(*prev);
                                    ts.push_back(t);
                                }
                                pc = std::make_shared<BSCurve<T, 2>>(interpolate(pts, ts, 3));
                            }
                            run.push_back(CoEdge<T>{e, fwd ? Orientation::Forward : Orientation::Reversed, pc});
                        }
                        std::vector<CoEdge<T>> rebuilt = run;
                        rebuilt.insert(rebuilt.end(), cs.begin() + std::ptrdiff_t(len), cs.end());
                        m.wire(wid).coedges = std::move(rebuilt);
                    }
                }
            // the faces of the middle out; its edges at the ends reduced to the vertices of the guide
            for (std::size_t j = 0; j < (c.loop ? 0u : 2u); ++j)
            {
                const VertexId v = copier.copy(c.vertex[j]);
                for (auto e : c.end[j].ends[c.end_k[j]])
                    for (auto x : {m.edge(copier.copy(e)).v1, m.edge(copier.copy(e)).v2})
                        if (x != v)
                            to[x] = v;
            }
            std::set<EdgeId> gone = others;
            for (std::size_t j = 0; j < (c.loop ? 0u : 2u); ++j)
                for (auto e : c.end[j].ends[c.end_k[j]])
                    gone.insert(copier.copy(e));
            for (auto g : cset[1])
                for (auto w : m.face(g).wires)
                    for (const auto &ce : m.wire(w).coedges)
                        if (const auto us = sv.users(ce.edge); std::ranges::all_of(us, [&](FaceId h) { return cset[1].contains(h); }))
                            gone.insert(ce.edge);
            for (auto g : cset[1])
            {
                const auto sh = sv.shell_of(g);
                std::erase_if(m.shell(sh).faces, [&](const FaceUse &fu) { return fu.face == g; });
                for (auto wid : m.face(g).wires)
                    m.erase(wid);
                m.erase(g);
            }
            std::set<VertexId> left;
            for (const auto &fu : sv.faces())
            {
                if (cset[1].contains(fu.face))
                    continue;
                for (auto wid : m.face(fu.face).wires)
                {
                    std::erase_if(m.wire(wid).coedges, [&](const CoEdge<T> &ce) { return gone.contains(ce.edge); });
                    for (const auto &ce : m.wire(wid).coedges)
                    {
                        auto &e = m.edge(ce.edge);
                        if (const auto it = to.find(e.v1); it != to.end())
                            e.v1 = it->second;
                        if (const auto it = to.find(e.v2); it != to.end())
                            e.v2 = it->second;
                        left.insert(e.v1), left.insert(e.v2);
                    }
                }
            }
            std::set<VertexId> dead;
            for (auto e : gone)
            {
                for (auto x : {m.edge(e).v1, m.edge(e).v2})
                    if (!left.contains(x))
                        dead.insert(x);
                m.erase(e);
            }
            for (const auto &[x, v] : to)
                if (!left.contains(x))
                    dead.insert(x);
            for (auto x : dead)
                if (m.alive(x))
                    m.erase(x);
            return sub;
        }

        /**
         * The refusal err of a full round whose free end is at an end face nearly tangent to both
         * sides (`Setup::near`), not within angular_tol: its free end is ill posed (the contacts
         * meet it at a grazing angle), its refusal says so first, with the angular_tol and the tol
         * a rounded end there would need (`nears`, PR 6). Only a refusal naming that end face.
         */
        template <std::floating_point T>
        void nearly_tangent_end(BuildError &err, const Setup<T> &q, const std::array<std::optional<CapMeasure<T>>, 2> &nears, const FilletOptions<T> &o,
                                const std::string &op)
        {
            // an end face nearly tangent to both sides, not within angular_tol: its free end is
            // ill posed (the contacts meet it at a grazing angle), its refusal says so (code
            // review of PR 6)
            // (only a refusal naming that end face: the free end there; the message and the
            // entities of the refusal kept, the indication added, code review of PR 6)
            if (err.code == BuildErrc::NonGeneric)
                for (std::size_t k = 0; k < 2; ++k)
                    if (q.near[k] > T(0) && std::ranges::contains(err.shapes, ShapeId{q.end_face[k]}))
                    {
                        // (first what the caller can act on, all of it: the angle and the gap
                        // a rounded end there would need; then the refusal of the free end,
                        // usage report of the guide, PR 6)
                        std::string what = std::format("{}: an end face nearly tangent to both sides (the sine of its angle with them {:.3g}, over "
                                                       "angular_tol = {:.3g}): too far from tangent for a rounded end, too near for the end face to "
                                                       "cut the full round",
                                                       op, q.near[k], o.angular_tol);
                        if (const auto &cm = nears[k]; cm && cm->gap <= nearly_tangent<T> * cm->radius)
                        {
                            const T angle = std::max(q.near[k], cm->turn);
                            what += std::format("; to round it, raise angular_tol over {:.3g}", angle);
                            if (cm->gap > o.tol)
                                what += std::format(" and tol over {:.3g} (the circle of its last ball up to {:.3g} off it, over tol = {:.3g})",
                                                    cm->gap, cm->gap, o.tol);
                        }
                        else
                            what += "; nor is it a rounded end drawn loosely (not of revolution about the axis of the last ball): change the end "
                                    "face, tangent to both sides or across them";
                        const std::string prefix = op + ": ";
                        what += " (its free end: " + (err.message.starts_with(prefix) ? err.message.substr(prefix.size()) : err.message) + ")";
                        err.message = std::move(what);
                        if (!std::ranges::contains(err.shapes, ShapeId{q.f[1]}))
                            err.shapes.push_back(q.f[1]);
                        break;
                    }
        }

        /**
         * The refusal err of a contact running off its face (a rib lower than the ball, or a side
         * given in part away from the middle, code review of PR 7): where faces joined
         * tangentially to that face (across an edge) are given in no set, it says to add them to
         * its set, in the form of `check_sets` (its reason stays unspecified: `TooLarge` means a
         * radius to reduce, a full round has none, PR 3).
         */
        template <std::floating_point T>
        void runs_off(const Model<T> &m, SolidId s, BuildError &err, const std::array<std::set<FaceId>, 3> &f, const FilletOptions<T> &o)
        {
            if (err.code != BuildErrc::NonGeneric || err.message.find("runs off its face") == std::string::npos)
                return;
            const blend_detail::SolidView<T> sv{m, s};
            static constexpr std::array<const char *, 3> names{"faces1", "middle", "faces2"};
            for (const auto &x : err.shapes)
                if (const auto *g = std::get_if<FaceId>(&x))
                    for (std::size_t k : {std::size_t{0}, std::size_t{2}})
                        if (f[k].contains(*g))
                        {
                            std::vector<FaceId> add;
                            for (auto w : m.face(*g).wires)
                                for (const auto &ce : m.wire(w).coedges)
                                    if (!m.edge(ce.edge).degenerate)
                                        for (auto h : sv.users(ce.edge))
                                            if (h != *g && !f[0].contains(h) && !f[1].contains(h) && !f[2].contains(h) && !std::ranges::contains(add, h) &&
                                                face_blend_detail::smooth(m, sv, ce.edge, *g, h, o.angular_tol))
                                                add.push_back(h);
                            if (add.empty())
                            {
                                // (no face to add: a side in patches, the contact running off a
                                // patch near an end of the chain; merged, built, code review of PR 7)
                                if (f[k].size() > 1 && err.message.find("unify_faces") == std::string::npos)
                                    err.message += std::format("; the side in {} faces: merge them where they lie on one surface or join smoothly "
                                                               "(unify_faces), then give the face merged",
                                                               f[k].size());
                                return;
                            }
                            std::string list;
                            for (std::size_t i = 0; i < add.size(); ++i)
                                list += (i == 0 ? "" : ", ") + named(add[i]);
                            err.message += std::format("; the contact may run onto faces joined tangentially to that side: add to {} {}", names[k], list);
                            err.shapes.insert(err.shapes.end(), add.begin(), add.end());
                            return;
                        }
        }

        /**
         * The refusal err of a full round whose end is a rounded end in pieces at a looser
         * `angular_tol` (finishing pass of PR 7c): a piece of the end 10 to 1000 tol wide made a
         * plane (`make_prism` of an arc that short) turns by more than angular_tol from its
         * neighbours, so the end is not read as one round; the sides then go on past it (a set
         * given in part, naming the pieces of the end) and the balls nest once they are added.
         * Where the faces next to each other across an edge ending on the rim of the middle turn
         * by more than angular_tol but within `nearly_tangent`, and at twice the largest such turn
         * the sets completed hold a rounded end in pieces, the message says to raise angular_tol
         * there (followed, built), and no longer to fillet the edges (refused as a chain blended in
         * part).
         */
        template <std::floating_point T>
        void turned_end(const Model<T> &m, SolidId s, BuildError &err, const std::array<std::span<const FaceId>, 3> &given, const FilletOptions<T> &o)
        {
            const std::string nest = "the balls of the full round nest";
            if (err.code != BuildErrc::NonGeneric || (err.reason != RefusalReason::PartialChain && err.message.find(nest) == std::string::npos))
                return;
            if (!m.alive(s))
                return;
            const blend_detail::SolidView<T> sv{m, s};
            std::array<std::set<FaceId>, 3> f;
            for (std::size_t k = 0; k < 3; ++k)
                f[k].insert(given[k].begin(), given[k].end());
            const auto &mid = f[1];
            // the largest turn over angular_tol, within nearly_tangent, between two faces off the
            // middle across an edge at a vertex of its rim
            T turn{};
            std::set<VertexId> rim;
            for (auto g : mid)
                for (auto w : m.face(g).wires)
                    for (const auto &ce : m.wire(w).coedges)
                        if (const auto &ed = m.edge(ce.edge); !ed.degenerate)
                            rim.insert(ed.v1), rim.insert(ed.v2);
            for (const VertexId v : rim)
                for (const EdgeId x : sv.edges_at(v))
                {
                    const auto us = sv.users(x);
                    if (m.edge(x).degenerate || us.size() != 2 || mid.contains(us[0]) || mid.contains(us[1]))
                        continue;
                    const auto na = normal_on(m, sv, us[0], x, v), nb = normal_on(m, sv, us[1], x, v);
                    if (!na || !nb || !(*na * *nb > T(0)))
                        continue;
                    if (const T t = norm(cross(*na, *nb)); t > o.angular_tol && t <= nearly_tangent<T>)
                        turn = std::max(turn, t);
                }
            if (!(turn > T(0)))
                return;
            const T loose = std::min(T(2) * turn, nearly_tangent<T>);
            try
            {
                for (bool grew = true; grew;)
                {
                    grew = false;
                    const auto add = missing_faces(m, sv, f, o.tol, loose);
                    for (std::size_t k = 0; k < 3; ++k)
                        for (auto g : add[k])
                            grew = f[k].insert(g).second || grew;
                }
                if (rounded_ends_in_pieces(m, sv, f, o.tol, loose).empty())
                    return;
            }
            catch (const std::exception &)
            {
                return;
            }
            const std::string advice = std::format("an end of the middle is a rounded end in pieces whose faces turn by up to {:.3g} at their edges "
                                                   "(over angular_tol = {:.3g}: a narrow piece of the end made a plane, say): raise angular_tol to {:.3g} "
                                                   "(then complete the sets with full_round_sets)",
                                                   turn, o.angular_tol, loose);
            if (const auto at = err.message.find(nest); at != std::string::npos)
            {
                // (the advice to fillet the edges refused there: a chain of tangent edges blended in part)
                const auto colon = err.message.find("): ", at);
                err.message = err.message.substr(0, colon == std::string::npos ? err.message.size() : colon + 3) + advice;
            }
            else
                err.message += "; rather than adding them: " + advice;
        }

        /**
         * The reason of a refusal of a full round: `PartialChain` for a set given in part (set by
         * `check_sets`, usage report of PR 7); unspecified otherwise, as before (the reasons of the
         * blends of edges it is built on speak of a radius it does not have, PR 3).
         */
        template <typename V>
        auto full_round_reason(BuildResult<V> r) -> BuildResult<V>
        {
            if (!r && r.error().reason != RefusalReason::PartialChain)
                return blend_detail::without_reason(std::move(r));
            if (!r)
                r.error().limit = std::numeric_limits<double>::quiet_NaN();
            return r;
        }

        /// The edges of the face f when it is narrower than tol: one wire of two edges or more,
        /// every point of each (9 inside it) within tol of another edge of the wire (a lune of two
        /// arcs, or of an arc and a split one, of no width).
        template <std::floating_point T>
        auto narrow_of(const Model<T> &m, FaceId f, T tol) -> std::optional<std::vector<EdgeId>>
        {
            const auto &fc = m.face(f);
            if (fc.wires.size() != 1 || m.wire(fc.wires.front()).coedges.size() < 2)
                return std::nullopt;
            const auto &ces = m.wire(fc.wires.front()).coedges;
            std::vector<EdgeId> es;
            for (const auto &ce : ces)
            {
                const auto &ed = m.edge(ce.edge);
                if (!ed.curve || ed.degenerate || std::ranges::contains(es, ce.edge))
                    return std::nullopt;
                es.push_back(ce.edge);
            }
            for (auto e : es)
            {
                const auto &a = m.edge(e);
                for (int i = 1; i < 10; ++i)
                {
                    const auto p = a.curve->value(a.u1 + (a.u2 - a.u1) * T(i) / T(10));
                    bool near = false;
                    for (auto x : es)
                        if (x != e)
                        {
                            const auto &b = m.edge(x);
                            for (int j = 0; j <= 4 && !near; ++j)
                            {
                                const T s = b.u1 + (b.u2 - b.u1) * T(j) / T(4);
                                near = extrema_curve_point(*b.curve, p, s, T(1e-12))[1] <= tol;
                            }
                        }
                    if (!near)
                        return std::nullopt;
                }
            }
            return es;
        }

        /// A lune too narrow to be kept (code reviews of PR 7): a face made of two edges between
        /// the same vertices, within `lune_width` tol of each other; a solid holding one 1.3 to 1.8
        /// tol wide passes `check` but is neither meshed nor read back from STEP.
        template <std::floating_point T>
        inline constexpr T lune_width = T(10);

        template <std::floating_point T>
        auto lune_of(const Model<T> &m, FaceId f, T tol) -> std::optional<std::array<EdgeId, 2>>
        {
            const auto es = narrow_of(m, f, lune_width<T> * tol);
            if (!es || es->size() != 2)
                return std::nullopt;
            const auto &a = m.edge((*es)[0]), &b = m.edge((*es)[1]);
            if (std::set{a.v1, a.v2} != std::set{b.v1, b.v2})
                return std::nullopt;
            return std::array{(*es)[0], (*es)[1]};
        }

        /**
         * The lunes of r dropped (code reviews of PR 7): a lune of stage 5 of two arcs within
         * `lune_width` tol of each other (`lune_of`), whose neighbours across it are tangent within
         * angular_tol, the normals the same way. The face is removed, the face on the other side of
         * its second edge given the first instead, its pcurve a polyline through projections of the
         * edge, adaptive (`allowed`: what the check of the result admits between the edge and that
         * face, at the points and at the middle and quarters of each segment; the tolerance of the
         * edge raised to it); `fresh` updated. A lune that cannot be dropped is left, and
         * `kept_within` refuses it.
         */
        template <std::floating_point T>
        void drop_lunes(Model<T> &m, SolidId r, std::set<FaceId> &fresh, T tol, T allowed, T angular_tol, const StopRequested &stop, const std::string &op)
        {
            const auto sh = m.solid(r).outer;
            for (auto f : std::vector<FaceId>(fresh.begin(), fresh.end()))
            {
                const auto es = lune_of(m, f, tol);
                if (!es)
                    continue;
                const EdgeId ea = (*es)[0], eb = (*es)[1];
                const Edge<T> a = m.edge(ea), b = m.edge(eb);
                if (std::set{a.v1, a.v2} != std::set{b.v1, b.v2})
                    continue;
                const blend_detail::SolidView<T> sv{m, r};
                const auto ua = sv.users(ea), ub = sv.users(eb);
                if (ua.size() != 2 || ub.size() != 2)
                    continue;
                const FaceId fa = ua[0] == f ? ua[1] : ua[0], fb = ub[0] == f ? ub[1] : ub[0];
                const auto pa = sv.pcurve(fa, ea), pb = sv.pcurve(fb, eb);
                if (!pa || !pb || fa == f || fb == f || fa == fb)
                    continue;
                const auto &sa = *m.face(fa).surface, &sb = *m.face(fb).surface;
                // (the pcurve of eb on fb: its parameter is not that of eb where the blends made it
                // so; the nearest of 65 points on it as the guess of each projection)
                const auto [pb1, pb2] = pb->bounds();
                auto guess = [&](const point<T, 3> &p) {
                    point<T, 2> best = pb->value(pb1);
                    T d = std::numeric_limits<T>::infinity();
                    for (int j = 0; j <= 64; ++j)
                    {
                        const auto g = pb->value(pb1 + (pb2 - pb1) * T(j) / T(64));
                        if (const T dj = norm(sb.value(g[0], g[1]) - p); dj < d)
                            d = dj, best = g;
                    }
                    return best;
                };
                // (a polyline in the parameters of fb, through the projections of points of ea: the
                // parameter of the edge along a skin kinks where its rational segments meet, and a
                // cubic would not follow it; a segment halved while its middle is off the projection
                // of the middle of the edge by more than tol / 4, fewer than 2^16 segments)
                auto project = [&](T u) {
                    const auto p = a.curve->value(u);
                    const auto g = guess(p);
                    const auto y = extrema_surf_pnt(sb, p, g[0], g[1], tol / T(100));
                    return point<T, 2>{y[0], y[1]};
                };
                std::vector<T> uas;
                points_vector<T, 2> uvs;
                for (int i = 0; i <= 32; ++i)
                {
                    uas.push_back(a.u1 + (a.u2 - a.u1) * T(i) / T(32));
                    uvs.push_back(project(uas.back()));
                }
                // (a segment found within tol / 4 is not looked at again: only the new ones are)
                std::vector<bool> settled(uas.size() - 1, false);
                for (bool split = true; split && uas.size() < (std::size_t{1} << 15);)
                {
                    detail::stop_point(stop, op);
                    split = false;
                    std::vector<T> nu{uas.front()};
                    points_vector<T, 2> nv{uvs.front()};
                    std::vector<bool> ns;
                    for (std::size_t i = 0; i + 1 < uas.size(); ++i)
                    {
                        bool halved = false;
                        if (!settled[i])
                        {
                            const T um = (uas[i] + uas[i + 1]) / T(2);
                            const auto mid = (uvs[i] + uvs[i + 1]) / T(2);
                            const auto on = project(um);
                            if (norm(sb.value(mid[0], mid[1]) - sb.value(on[0], on[1])) > tol / T(4))
                                nu.push_back(um), nv.push_back(on), ns.push_back(false), split = halved = true;
                        }
                        nu.push_back(uas[i + 1]), nv.push_back(uvs[i + 1]), ns.push_back(!halved);
                    }
                    uas = std::move(nu), uvs = std::move(nv), settled = std::move(ns);
                }
                // (the edge against fb at the points and at the middle and quarters of each
                // segment: the tolerance of the edge kept; the faces either side tangent)
                T gap{}, turn{};
                for (std::size_t i = 0; i < uas.size(); ++i)
                {
                    gap = std::max(gap, norm(sb.value(uvs[i][0], uvs[i][1]) - a.curve->value(uas[i])));
                    if (i > 0 && i + 1 < uas.size())
                    {
                        const auto na = sv.outward(fa, sa, pa->value(uas[i])), nb = sv.outward(fb, sb, uvs[i]);
                        const T s = norm(cross(na, nb));
                        // (not `std::isfinite`: a comparison is false on a NaN on every platform)
                        turn = std::max(turn, na * nb > T(0) && s <= std::numeric_limits<T>::max() ? s : T(1));
                    }
                    if (i + 1 < uas.size())
                        for (const T w : {T(0.25), T(0.5), T(0.75)})
                        {
                            const auto q = (T(1) - w) * uvs[i] + w * uvs[i + 1];
                            gap = std::max(gap, norm(sb.value(q[0], q[1]) - a.curve->value(uas[i] + w * (uas[i + 1] - uas[i]))));
                        }
                }
                if (!(gap <= allowed) || !(turn <= angular_tol))
                    continue;
                std::vector<T> knots{uas.front()};
                knots.insert(knots.end(), uas.begin(), uas.end());
                knots.push_back(uas.back());
                auto pc = std::make_shared<BSCurve<T, 2>>(uvs, knots, std::size_t{1});
                std::optional<std::pair<WireId, std::size_t>> at;
                for (auto w : m.face(fb).wires)
                    for (std::size_t i = 0; i < m.wire(w).coedges.size(); ++i)
                        if (m.wire(w).coedges[i].edge == eb)
                            at = {w, i};
                if (!at)
                    continue;
                auto &ce = m.wire(at->first).coedges[at->second];
                ce.pcurve = pc;
                // (eb run from its v1 forward: ea the same way when it starts there)
                ce.orient = (ce.orient == Orientation::Forward) == (a.v1 == b.v1) ? Orientation::Forward : Orientation::Reversed;
                ce.edge = ea;
                m.edge(ea).tol = std::max(m.edge(ea).tol, gap);
                for (auto v : {a.v1, a.v2})
                    m.vertex(v).tol = std::max(m.vertex(v).tol, m.edge(ea).tol);
                auto &faces = m.shell(sh).faces;
                std::erase_if(faces, [&](const FaceUse &fu) { return fu.face == f; });
                const auto w = m.face(f).wires.front();
                m.erase(f);
                m.erase(w);
                m.erase(eb);
                fresh.erase(f);
            }
        }

        /// What a result keeps of the tolerances (`kept_within`).
        template <std::floating_point T>
        struct Kept
        {
            T turn{}; ///< the largest sine between the faces along an edge of a face made, where they are nearly tangent (a fold, a NaN: 1)
            T off{};  ///< the largest gap between an end of an edge at a vertex of a face made and that vertex
            std::size_t lenses{}; ///< faces made narrower than tol (`narrow_of`): lunes turned back, or whose neighbours do not join
        };

        /**
         * What the result r keeps of the tolerances, on what the full round made (the faces
         * `fresh`): along each edge of such a face whose two faces are nearly tangent at its middle
         * (a sine under 1e-2, the normals the same way: the joints of the fillets, a fillet with a
         * side or a sphere), the largest sine between their normals at 65 points, a normal turned
         * back or not a number counted as 1; at each vertex of such a face, the largest gap
         * between it and an end of an edge there. Not the tolerances stored, and not the entities
         * given far from the fillets (code reviews of PR 7).
         */
        template <std::floating_point T>
        auto kept_within(const Model<T> &m, SolidId r, const std::set<FaceId> &fresh, T tol) -> Kept<T>;

        /**
         * The faults `check` finds, with the tolerances it reads, on what a full round of the solid
         * s (blended on its copy ns) made in its result r: the faces of r on a surface that no face
         * of s or ns is on (its fillets,
         * the spheres of its ends, the fillets merged on one primitive) and the faces sharing an
         * edge with them (the sides cut along the contacts). Not the faces kept from s far from the
         * fillets: a solid given with faults is not refused for them (code review of PR 7b).
         */
        template <std::floating_point T>
        auto made_faults(const Model<T> &m, SolidId s, SolidId ns, SolidId r, std::vector<FaceId> *where = nullptr) -> std::vector<CheckEntry>
        {
            std::set<const Surface<T, 3> *> given;
            for (auto x : {s, ns})
                for (auto f : explore<FaceId>(m, ShapeId{x}))
                    given.insert(m.face(f).surface.get());
            const auto faces = explore<FaceId>(m, ShapeId{r});
            std::set<FaceId> made;
            std::set<EdgeId> edges;
            for (auto f : faces)
                if (!given.contains(m.face(f).surface.get()))
                {
                    made.insert(f);
                    for (auto e : explore<EdgeId>(m, ShapeId{f}))
                        edges.insert(e);
                }
            std::set<FaceId> near = made;
            for (auto f : faces)
                if (!made.contains(f))
                    for (auto e : explore<EdgeId>(m, ShapeId{f}))
                        if (edges.contains(e))
                        {
                            near.insert(f);
                            break;
                        }
            std::vector<CheckEntry> r_;
            for (auto f : near)
            {
                auto es = check(m, ShapeId{f}).entries;
                if (where && !es.empty())
                    where->push_back(f);
                for (auto &e : es)
                    r_.push_back(std::move(e));
            }
            return r_;
        }

        /**
         * A refusal of the full round of the faces given (`NonGeneric`) where one of them fails
         * `check` already: said first, the face named, the refusal kept after it. A fault of the
         * solid given came out as what it caused (blends that do not join, advising to lower tol;
         * second code review of PR 7b); the faces given are not checked when the full round builds
         * (as before: a face given with a fault that does not stop it is not refused for it).
         */
        template <std::floating_point T>
        auto given_faults(const Model<T> &m, std::array<std::span<const FaceId>, 3> given, BuildResult<SolidId> r) -> BuildResult<SolidId>
        {
            if (r || r.error().code != BuildErrc::NonGeneric)
                return r;
            for (const auto &fs : given)
                for (auto g : fs)
                    if (m.alive(g))
                        if (const auto c = check(m, ShapeId{g}); !c.ok())
                        {
                            auto e = r.error();
                            const auto at = e.message.find(": ");
                            const auto op = at == std::string::npos ? std::string{} : e.message.substr(0, at);
                            e.message = std::format("{}: a face given fails check ({} {}): repair it first (check on the solid given shows the fault); "
                                                    "then: {}",
                                                    op, to_string(c.entries.front().issue), c.entries.front().detail,
                                                    at == std::string::npos ? e.message : e.message.substr(at + 2));
                            if (!std::ranges::contains(e.shapes, ShapeId{g}))
                                e.shapes.insert(e.shapes.begin(), ShapeId{g});
                            return std::unexpected(std::move(e));
                        }
            return r;
        }

        /**
         * The full round r of s refused when `made_faults` finds a fault (code review of PR 7b): the
         * faces of s that the faulty faces of r come from named (a side cut by the contacts: the
         * face of s on its surface; a fillet made has none), the first fault of `check` in the
         * message. A face of s that fails `check` already, cut by the contacts: the fault is said
         * to be in the solid given, to repair first (second code review of PR 7b).
         */
        template <std::floating_point T>
        void refuse_made_faults(const Model<T> &m, SolidId s, SolidId ns, SolidId r, const std::string &op)
        {
            std::vector<FaceId> where;
            const auto faults = made_faults(m, s, ns, r, &where);
            if (faults.empty())
                return;
            std::vector<ShapeId> named;
            std::optional<CheckEntry> given;
            const auto of_s = explore<FaceId>(m, ShapeId{s});
            for (auto f : where)
                for (auto g : of_s)
                    if (m.face(g).surface == m.face(f).surface && !std::ranges::contains(named, ShapeId{g}))
                    {
                        named.push_back(g);
                        if (const auto c = check(m, ShapeId{g}); !given && !c.ok())
                            given = c.entries.front();
                    }
            if (given)
                throw BuildFailure(BuildError{BuildErrc::NonGeneric,
                                              std::format("{}: a face of the solid given fails check already ({} {}) and the full round cuts it (not "
                                                          "handled): repair the faces named first (check on the solid given shows the fault)",
                                                          op, to_string(given->issue), given->detail),
                                              std::move(named)});
            throw BuildFailure(BuildError{BuildErrc::NonGeneric,
                                          std::format("{}: what the fillets of the pieces made fails check ({} faults on {} faces, the first: {} {}; the "
                                                      "faces named: those of the solid given that the faulty faces cut; not handled): {}",
                                                      op, faults.size(), where.size(), to_string(faults.front().issue), faults.front().detail,
                                                      fillet_edges_instead),
                                          std::move(named)});
        }

        template <std::floating_point T>
        auto kept_within(const Model<T> &m, SolidId r, const std::set<FaceId> &fresh, T tol) -> Kept<T>
        {
            const blend_detail::SolidView<T> sr{m, r};
            Kept<T> k;
            std::set<VertexId> at;
            // (finite, read on the bits for float and double, by comparisons otherwise: false on a
            // NaN or an infinity whatever the compiler makes of `std::isfinite` or of a comparison
            // with a NaN; `std::max` keeps its first argument against a NaN, so a NaN never
            // reaches it)
            auto finite = [](T x) {
                if constexpr (std::numeric_limits<T>::is_iec559 && sizeof(T) == 8)
                    return (std::bit_cast<std::uint64_t>(x) & 0x7ff0000000000000ull) != 0x7ff0000000000000ull;
                else if constexpr (std::numeric_limits<T>::is_iec559 && sizeof(T) == 4)
                    return (std::bit_cast<std::uint32_t>(x) & 0x7f800000u) != 0x7f800000u;
                else
                    return x >= -std::numeric_limits<T>::max() && x <= std::numeric_limits<T>::max();
            };
            auto finite_point = [&](const point<T, 3> &p) { return std::ranges::all_of(p, finite); };
            for (auto f : fresh)
                for (auto w : m.face(f).wires)
                    for (const auto &ce : m.wire(w).coedges)
                    {
                        const auto &ed = m.edge(ce.edge);
                        at.insert(ed.v1), at.insert(ed.v2);
                        if (!ed.curve || ed.degenerate)
                            continue;
                        const auto us = sr.users(ce.edge);
                        if (us.size() != 2 || us[0] == us[1])
                            continue;
                        const auto pa = sr.pcurve(us[0], ce.edge), pb = sr.pcurve(us[1], ce.edge);
                        if (!pa || !pb)
                            continue;
                        auto normals = [&](T u) {
                            return std::pair{sr.outward(us[0], *m.face(us[0]).surface, pa->value(u)), sr.outward(us[1], *m.face(us[1]).surface, pb->value(u))};
                        };
                        auto sine = [&](T u) -> T {
                            const auto [na, nb] = normals(u);
                            const T s = norm(cross(na, nb));
                            return na * nb > T(0) && finite(s) ? s : T(1);
                        };
                        // (nearly tangent or folded at its middle, the normals either way: a joint
                        // meant G1, a fold counted 1; a sharp edge otherwise)
                        {
                            const auto [na, nb] = normals((ed.u1 + ed.u2) / T(2));
                            if (const T s = norm(cross(na, nb)); finite(s) && !(s < T(1e-2)))
                                continue;
                        }
                        // (65 points along it)
                        for (int i = 0; i < 65; ++i)
                            k.turn = std::max(k.turn, sine(ed.u1 + (ed.u2 - ed.u1) * (T(i) + T(0.5)) / T(65)));
                    }
            for (auto f : fresh)
                k.lenses += narrow_of(m, f, tol).has_value() || lune_of(m, f, tol).has_value();
            for (auto e : explore<EdgeId>(m, ShapeId{r}))
            {
                const auto &ed = m.edge(e);
                if (!ed.curve || ed.degenerate)
                    continue;
                for (const auto &[v, u] : {std::pair{ed.v1, ed.u1}, std::pair{ed.v2, ed.u2}})
                    if (at.contains(v))
                    {
                        const auto q = ed.curve->value(u);
                        const auto &p = m.vertex(v).pnt;
                        const T g = norm(q - p);
                        k.off = finite_point(q) && finite_point(p) && finite(g) ? std::max(k.off, g) : std::numeric_limits<T>::infinity();
                    }
            }
            return k;
        }

        /**
         * The fillets of consecutive pieces on one primitive (`EdgeBlend::exact`, the same
         * cylinder, cone or torus) merged into one face on the result r, the edges of their
         * contacts joined where they meet on one face (file header of PR 7): a full round along a
         * middle cut obliquely is one cylinder, as on the middle in one face.
         */
        template <std::floating_point T>
        void merge_primitives(Model<T> &m, SolidId r, const std::vector<EdgeBlend<T>> &used, T tol, std::set<FaceId> &fresh, bool loop = false)
        {
            const auto sh = m.solid(r).outer;
            auto face_on = [&](const Surface<T, 3> *s) -> std::optional<FaceUse> {
                for (const auto &fu : m.shell(sh).faces)
                    if (m.face(fu.face).surface.get() == s)
                        return fu;
                return std::nullopt;
            };
            std::vector<VertexId> at;
            // (the fillet g on a primitive: its face; nothing otherwise)
            auto primitive_face = [&](const EdgeBlend<T> &g) -> std::optional<FaceUse> {
                const bool primitive = g.exact && g.surface && dynamic_cast<const ElementarySurface<T> *>(g.surface.get());
                return primitive ? face_on(g.surface.get()) : std::nullopt;
            };
            // (the faces a and b of one primitive merged, the ends of the edge they share kept
            // for the joins of the edges; the merged face, or nothing)
            auto merge = [&](const FaceUse &a, const FaceUse &b) -> std::optional<FaceUse> {
                if (a.face == b.face || typeid(*m.face(a.face).surface) != typeid(*m.face(b.face).surface))
                    return std::nullopt;
                // (the edge they share: the arc of the section between them)
                std::vector<EdgeId> mine;
                for (auto w : m.face(a.face).wires)
                    for (const auto &ce : m.wire(w).coedges)
                        mine.push_back(ce.edge);
                std::vector<VertexId> ends;
                for (auto w : m.face(b.face).wires)
                    for (const auto &ce : m.wire(w).coedges)
                        if (std::ranges::contains(mine, ce.edge))
                            ends.push_back(m.edge(ce.edge).v1), ends.push_back(m.edge(ce.edge).v2);
                const auto merged = merge_faces(m, a, b, tol);
                if (merged)
                {
                    fresh.erase(a.face), fresh.erase(b.face), fresh.insert(merged->face);
                    at.insert(at.end(), ends.begin(), ends.end());
                }
                return merged;
            };
            std::optional<FaceUse> run;
            for (const auto &g : used)
            {
                const auto here = primitive_face(g);
                if (!here)
                {
                    run.reset();
                    continue;
                }
                if (run)
                    if (const auto merged = merge(*run, *here))
                    {
                        run = merged;
                        continue;
                    }
                run = here;
            }
            // (round a loop: the last run with the first fillet, when they are two faces of one
            // primitive; one face all round is kept as it is, PR 7b)
            if (loop && run && used.size() > 1)
                if (const auto first = primitive_face(used.front()))
                    (void)merge(*run, *first);
            if (!at.empty())
            {
                // (the edges of a contact on one curve, then on curves that meet smoothly: the
                // pieces of a line or of a B-spline; only where the fillets were merged)
                const auto faces = m.shell(sh).faces;
                join_edges(m, std::span<const FaceUse>{faces}, std::span<const VertexId>{at});
                const auto now = m.shell(sh).faces;
                join_smooth_edges(m, std::span<const FaceUse>{now}, tol, std::span<const VertexId>{at});
            }
        }

        /**
         * The full round of a chain of guides (file header of PR 7): the sets checked
         * (`chain_setup`), the pieces found (`pieces_of`), the geometry of each, the copy reduced
         * (`reduce`), the blends of its pieces of guide in a chain (`blend_detail::blend`), the
         * fillets on one primitive merged (`merge_primitives`).
         */
        template <std::floating_point T>
        auto chain_round(Model<T> &m, SolidId s, std::span<const FaceId> faces1, std::span<const FaceId> middle, std::span<const FaceId> faces2,
                         const FilletOptions<T> &o, const std::string &op) -> SolidId
        {
            const auto c = chain_setup(m, s, faces1, middle, faces2, o, op);
            // (the ends of the chain as the setup of one face: a nearly tangent end, its measure,
            // for the refusal of its free end, code review of PR 7)
            Setup<T> ends;
            ends.f[1] = c.f[1].front();
            std::pair<T, std::array<FaceId, 3>> shortest{std::numeric_limits<T>::infinity(), {}};
            // (the breaks of the sets nearest one another along the guide, for the messages: the
            // shortest piece, or a break of the other side off a joint of the pieces by more than
            // tol and up to 200 tol (where the blends of the pieces stop joining), which makes no
            // piece of its own; round a loop the message gave the shortest
            // piece, 1.04 for breaks 6e-6 apart, code review of PR 7b)
            T nearest_breaks = std::numeric_limits<T>::infinity();
            bool blending = false;
            FaceId narrow;
            T radius = std::numeric_limits<T>::infinity();
            // what to lower tol under for the blends of the pieces to join within the tolerances:
            // breaks of two sets within 200 tol of each other apart for the blends of stage 4
            // (which bring a joint within 100 tol of an edge onto it), and tol under the radius of
            // the ball times angular_tol (the arcs of the joints within angular_tol of tangent)
            // (the advice: a narrow face merged with its neighbours, tol lowered otherwise)
            auto advice = [&](T x, const std::string &more) {
                // (pieces shorter than tol: breaks found apart where they are one place, tol
                // lowered already past what the faces given hold; no figure to lower tol to, the
                // breaks to move)
                if (shortest.first < o.tol && !narrow.valid())
                    return std::format("breaks of the sets this near one another are not handled at this tol: move the breaks of the faces named "
                                       "{:.3g} apart at least, or merge them",
                                       T(200) * o.tol);
                if (narrow.valid())
                    return std::format("merge {}, a face narrower than the breaks of its neighbours, with them (unify_faces, faces on one surface)",
                                       named(narrow));
                return std::format("lower tol under {:.3g}{}, or move the breaks of the faces named further apart", x, more);
            };
            auto lower = [&] {
                T x = o.tol / T(10);
                if (shortest.first <= T(200) * o.tol)
                    x = std::min(x, shortest.first / T(200));
                if (std::isfinite(radius))
                    x = std::min(x, radius * o.angular_tol / T(10));
                return x;
            };
            // (approx_tol to lower with tol: skins within approx_tol of the exact fillets turn by as
            // much over the radius, and their contacts end as far from the vertices)
            auto skin = [&] {
                T x = lower();
                if (std::isfinite(radius))
                    x = std::min(x, radius * o.angular_tol / T(10));
                return o.approx_tol > x ? std::format(" and approx_tol under {:.3g}", x) : std::string{};
            };
            std::array<std::optional<CapMeasure<T>>, 2> nears;
            const auto size = detail::arena_size(m);
            detail::ShapeCopier<T> copier{m, Placement<T>{}};
            try
            {
                const auto ps = pieces_of(m, s, c, o, op);
                // (the shortest piece: breaks of two sets about 100 tol apart, where the blends of
                // the chain cannot put their contacts, code review of PR 7)
                for (const auto &p : ps)
                {
                    const auto &e = m.edge(c.guide[p.i]);
                    if (const T d = norm(e.curve->value(p.tb) - e.curve->value(p.ta)); d < shortest.first)
                        shortest = {d, p.f};
                }
                nearest_breaks = shortest.first;
                {
                    std::set<VertexId> breaks;
                    for (auto e : c.other)
                        breaks.insert(m.edge(e).v1), breaks.insert(m.edge(e).v2);
                    for (const auto &p : ps)
                    {
                        const auto &e = m.edge(c.guide[p.i]);
                        for (const T t : {p.ta, p.tb})
                        {
                            const auto at = e.curve->value(t);
                            // (the break of the other side nearest the joint, its offset along the
                            // guide: the break brought onto the guide, the distance from its foot
                            // to the joint; it was the offset on the other side, 9e-6 for 6e-6
                            // along the guide, second code review of PR 7b)
                            std::optional<point<T, 3>> near;
                            for (auto v : breaks)
                                if (const auto &q = m.vertex(v).pnt; !near || norm(q - at) < norm(*near - at))
                                    near = q;
                            if (near)
                            {
                                const T u = extrema_curve_point(*e.curve, *near, t, T(1e-14) * (T(1) + std::abs(e.curve->bounds()[1] - e.curve->bounds()[0])))[0];
                                if (const T d = norm(e.curve->value(u) - at); d > o.tol && d <= T(200) * o.tol)
                                    nearest_breaks = std::min(nearest_breaks, d);
                            }
                        }
                    }
                }
                // (a face of a set held by the shortest piece only: a face narrower than the
                // breaks, to merge with its neighbours rather than lower tol)
                for (std::size_t k = 0; k < 3; ++k)
                    if (shortest.first <= T(200) * o.tol && std::ranges::count_if(ps, [&](const Piece<T> &p) { return p.f[k] == shortest.second[k]; }) == 1 &&
                        c.set[k].size() > 1)
                        narrow = shortest.second[k];
                std::vector<EdgeBlend<T>> gs;
                {
                    const blend_detail::SolidView<T> sv{m, s};
                    for (const auto &p : ps)
                    {
                        detail::stop_point(o.stop, op);
                        auto [q, r] = piece_setup(m, s, sv, c, p, o, op);
                        std::array<std::optional<CapMeasure<T>>, 2> np;
                        for (std::size_t k = 0; k < 2; ++k)
                            if (r.chain_end[k])
                            {
                                const auto j = r.which[k];
                                ends.near[j] = q.near[k];
                                ends.end_face[j] = q.end_face[k];
                            }
                        gs.push_back(geometry<T>(m, q, o, op, nullptr, &np, &r));
                        for (std::size_t k = 0; k < 2; ++k)
                            if (r.chain_end[k] && np[k])
                                nears[r.which[k]] = np[k];
                    }
                }
                for (const auto &g : gs)
                    if (g.spine && g.contacts[0].curve)
                        for (int i = 0; i <= 4; ++i)
                        {
                            const T u = g.t1 + (g.t2 - g.t1) * T(i) / T(4);
                            radius = std::min(radius, norm(g.spine->value(u) - g.contacts[0].curve->value(u)));
                        }
                const auto ns = std::get<SolidId>(copier.copy(ShapeId{s}));
                const auto sub = reduce(m, ns, copier, c, ps, o.tol, op);
                std::set<FaceId> copied;
                for (const auto &fu : m.shell(m.solid(ns).outer).faces)
                    copied.insert(fu.face);
                blending = true;
                std::vector<EdgeBlend<T>> used = gs;
                auto r = blend_detail::blend(
                    m, ns, std::span<const EdgeId>{sub},
                    [&](SolidId, EdgeId e, detail::ShapeCopier<T> &cc, const FilletOptions<T> &oe) {
                        std::size_t j = 0;
                        while (j < sub.size() && cc.copy(sub[j]) != e)
                            ++j;
                        if (j == sub.size())
                            blend_detail::refuse<T>(op, "an edge blended that is not a piece of the chain of the full round", {e});
                        // (every option the geometry reads, as for one face)
                        const bool same = full_round_detail::same_geometry_options(oe, o);
                        EdgeBlend<T> g;
                        if (same)
                            g = gs[j];
                        else
                        {
                            const blend_detail::SolidView<T> sv{m, s};
                            auto [q, rg] = piece_setup(m, s, sv, c, ps[j], oe, op);
                            g = geometry<T>(m, q, oe, op, nullptr, nullptr, &rg);
                        }
                        used[j] = g;
                        g.edge = e;
                        g.contacts[0].face = cc.copy(copier.copy(ps[j].f[0]));
                        g.contacts[1].face = cc.copy(copier.copy(ps[j].f[2]));
                        for (auto &cap : g.caps)
                        {
                            cap.face = cc.copy(copier.copy(cap.face));
                            for (auto &pc : cap.pieces)
                                pc.face = cc.copy(copier.copy(pc.face));
                        }
                        return g;
                    },
                    o, op, true);
                // the faces the full round made: its fillets and the spheres of its rounded ends,
                // those of fillets merged on one primitive
                std::set<FaceId> fresh;
                {
                    std::set<const Surface<T, 3> *> made;
                    for (const auto &g : used)
                    {
                        made.insert(g.surface.get());
                        for (const auto &cap : g.caps)
                            made.insert(cap.sphere.get());
                    }
                    // (the spheres the blends put between two pieces whose sections differ, the
                    // lunes of stage 5: new faces too)
                    for (const auto &fu : m.shell(m.solid(r).outer).faces)
                        if (made.contains(m.face(fu.face).surface.get()) ||
                            (!copied.contains(fu.face) && dynamic_cast<const SphericalSurface<T> *>(m.face(fu.face).surface.get())))
                            fresh.insert(fu.face);
                }
                drop_lunes(m, r, fresh, o.tol, T(3) * o.tol + (std::ranges::any_of(used, [](const EdgeBlend<T> &g) { return !g.exact; }) ? o.approx_tol : T(0)),
                           o.angular_tol, o.stop, op);
                merge_primitives(m, r, used, o.tol, fresh, c.loop);
                // the tolerances promised, checked on what the full round made (code reviews of PR
                // 7): `kept_within`; the ends of edges within 3 tol of their vertices (breaks of two
                // sets within tol of each other taken as one place, each found within tol: the
                // contacts end up to 1.2 times as far apart), approx_tol more where a fillet is a
                // skin (its contacts within it of the exact ones)
                {
                    const bool skins = std::ranges::any_of(used, [](const EdgeBlend<T> &g) { return !g.exact; });
                    const auto k = kept_within(m, r, fresh, o.tol);
                    const T allowed = T(3) * o.tol + (skins ? o.approx_tol : T(0));
                    const bool turned = !(k.turn <= o.angular_tol) || k.lenses > 0, apart = !(k.off <= allowed);
                    if (turned || apart)
                    {
                        // (tol lowered: breaks of two sets near one another told apart; approx_tol
                        // with it where a fillet is a skin)
                        // (an edge ending off its vertex by about the distance between breaks taken as
                        // one place: tol lowered so that they are 200 tol apart at least, the blends of
                        // the pieces then joining them, code review of PR 7)
                        const T x = k.off > o.tol / T(2) && std::isfinite(k.off) ? std::min(lower(), k.off / T(300)) : lower();
                        // (a lune of the ball the blends put between two pieces whose sections differ
                        // by more than 10 tol + approx_tol, under lune_width tol wide, turned back or its
                        // neighbours not tangent: a face of no area, code reviews of PR 7)
                        if (k.lenses > 0)
                        {
                            std::vector<ShapeId> faces(shortest.second.begin(), shortest.second.end());
                            throw BuildFailure(BuildError{
                                BuildErrc::NonGeneric,
                                std::format("{}: the blends of two pieces meet across a lune of their ball under 10 tol wide that cannot be dropped (their "
                                            "sections {:.3g} apart or more, over 10 tol + approx_tol; not handled): {}",
                                            op, T(10) * o.tol + o.approx_tol, fillet_edges_instead),
                                std::move(faces)});
                        }
                        const auto what = advice(x, skins ? skin() : std::string{});
                        std::vector<ShapeId> faces(shortest.second.begin(), shortest.second.end());
                        throw BuildFailure(BuildError{
                            BuildErrc::NonGeneric,
                            std::format("{}: the fillets of the pieces meet off the tolerances (a turn of {:.3g} where angular_tol = {:.3g}, an edge "
                                        "ending {:.3g} off its vertex where {:.3g} is allowed; the breaks of the sets nearest {:.3g} apart along the "
                                        "guide, the ball {:.3g} in radius): {}",
                                        op, k.turn, o.angular_tol, k.off, allowed, nearest_breaks, radius, what),
                            std::move(faces)});
                    }
                }
                // what `check` sees on the faces made, with its own tolerances (code review of PR 7b)
                refuse_made_faults(m, s, ns, r, op);
                boolean_detail::erase_shape(m, ShapeId{ns});
                boolean_detail::erase_unused(m, size[1], size[0]);
                return r;
            }
            catch (const BuildFailure &e)
            {
                auto err = detail::to_originals(e.error(), {&copier});
                // (breaks of two sets within 200 tol of each other along the guide: the blends of
                // stage 4 put no two vertices of contacts within 100 tol of an edge; refused by
                // them with an internal message: what to do instead, code review of PR 7)
                nearly_tangent_end(err, ends, nears, o, op);
                if (err.code == BuildErrc::NonGeneric && blending && err.message.find("of the pieces") == std::string::npos && err.message.find("lune") == std::string::npos &&
                    err.message.find("nearly tangent") == std::string::npos)
                {
                    err.message = std::format("{}: the blends of the pieces do not join at these tolerances (the breaks of the sets nearest {:.3g} apart "
                                              "along the guide, the ball {:.3g} in radius): {} ({})",
                                              op, nearest_breaks, radius, advice(lower(), skin()), err.message);
                    for (auto f : shortest.second)
                        if (!std::ranges::contains(err.shapes, ShapeId{f}))
                            err.shapes.push_back(f);
                }
                // (no ball near a break of sets in patches of one surface: the patches merged, built
                // as the faces whole, code review of PR 7)
                if (err.message.find("no ball touches the three faces") != std::string::npos && (detail::stop_point(o.stop, op), unify_merges(m, s, c.set, {0, 1, 2}, o.tol)))
                    err.message += "; or merge the faces of the sets where they lie on one surface or join smoothly (unify_faces), then give the faces merged (new faces: find them on the solid)";
                // (the sets as given, faces1 first)
                auto given = c.set;
                if (c.swapped)
                    std::swap(given[0], given[2]);
                runs_off(m, s, err, given, o);
                throw BuildFailure(err);
            }
        }
    }

    /**
     * @brief The geometry of the full round fillet of the face `middle` of the solid `s` between
     * its neighbours `face1` and `face2` (file header): the surface, the centres of the balls
     * (`spine`; the radius at t is the distance from it to a contact) and the contacts on `face1`
     * and `face2`, every curve on the parameter of the edge between `middle` and `face1`
     * (`edge`). The model is not modified.
     */
    template <std::floating_point T>
    [[nodiscard]] auto full_round_geometry(const Model<T> &m, SolidId s, FaceId face1, FaceId middle, FaceId face2, const FilletOptions<T> &o = {})
        -> BuildResult<EdgeBlend<T>>
    {
        const std::string op = "full_round_geometry";
        return full_round_detail::full_round_reason(fillet_detail::guarded(op, [&] {
            const std::array<FaceId, 1> f1{face1}, fm{middle}, f2{face2};
            const auto q = full_round_detail::setup(m, s, std::span<const FaceId>{f1}, std::span<const FaceId>{fm}, std::span<const FaceId>{f2}, o, op);
            return full_round_detail::geometry(m, q, o, op);
        }));
    }

    /**
     * @brief The geometry of the full round fillet of the sets of faces `faces1`, `middle` and
     * `faces2` of the solid `s` (`fillet_full_round` on sets, PR 7 and 7b of stage 8): one
     * `EdgeBlend` per piece, in the order of the chain (round a loop from the first vertex of the
     * first edge of the guide), before the pieces on one primitive are merged. For each, `edge` is
     * the edge of the guide (the edges of the middle with `faces1`; with `faces2` where only that
     * side is closed along the middle, the closed side taken first) of the solid given, `t1` and
     * `t2` its range on that edge. One face in each set: the one `EdgeBlend` of the overload of
     * one face each. The model is not modified.
     *
     * Refused as `fillet_full_round`, a set given in part with the reason `PartialChain` and the
     * faces to add named (`full_round_sets` completes the sets).
     */
    template <std::floating_point T>
    [[nodiscard]] auto full_round_geometry(const Model<T> &m, SolidId s, std::span<const FaceId> faces1, std::span<const FaceId> middle,
                                           std::span<const FaceId> faces2, const FilletOptions<T> &o = {}) -> BuildResult<std::vector<EdgeBlend<T>>>
    {
        const std::string op = "full_round_geometry";
        auto distinct = [](std::span<const FaceId> fs) {
            std::vector<FaceId> r;
            for (auto f : fs)
                if (!std::ranges::contains(r, f))
                    r.push_back(f);
            return r;
        };
        const auto d1 = distinct(faces1), dm = distinct(middle), d2 = distinct(faces2);
        return full_round_detail::full_round_reason(fillet_detail::guarded(op, [&] {
            std::vector<EdgeBlend<T>> gs;
            if (d1.size() == 1 && dm.size() == 1 && d2.size() == 1)
            {
                const auto q = full_round_detail::setup(m, s, std::span<const FaceId>{d1}, std::span<const FaceId>{dm}, std::span<const FaceId>{d2}, o, op, false);
                gs.push_back(full_round_detail::geometry(m, q, o, op));
                return gs;
            }
            const auto c = full_round_detail::chain_setup(m, s, faces1, middle, faces2, o, op);
            const auto ps = full_round_detail::pieces_of(m, s, c, o, op);
            const blend_detail::SolidView<T> sv{m, s};
            for (const auto &p : ps)
            {
                detail::stop_point(o.stop, op);
                auto [q, r] = full_round_detail::piece_setup(m, s, sv, c, p, o, op);
                auto g = full_round_detail::geometry<T>(m, q, o, op, nullptr, nullptr, &r);
                g.edge = c.guide[p.i];
                gs.push_back(std::move(g));
            }
            return gs;
        }));
    }

    template <std::floating_point T>
    [[nodiscard]] auto full_round_geometry(const Model<T> &m, SolidId s, const std::vector<FaceId> &faces1, const std::vector<FaceId> &middle,
                                           const std::vector<FaceId> &faces2, const FilletOptions<T> &o = {}) -> BuildResult<std::vector<EdgeBlend<T>>>
    {
        return full_round_geometry(m, s, std::span<const FaceId>{faces1}, std::span<const FaceId>{middle}, std::span<const FaceId>{faces2}, o);
    }

    /**
     * @brief The sets of faces of a full round completed from those given (PR 7b of stage 8): the
     * faces joined tangentially to a set along the middle that its chain needs, added to it until
     * none is missing, as the refusal `PartialChain` of `fillet_full_round` names them; in the
     * order given, the faces added after. Not a propagation of tangency: the end faces of the
     * middle (a rounded end, in one face or several, an end tangent to one side) are not added. For an interface, a
     * "complete" action from one face of each set.
     *
     * Refused (`InvalidId`): a set empty, a face dead or not of the solid, a face in two sets, a
     * side with no edge with the middle, a face of faces1 joined tangentially to one of faces2
     * along an edge (one flank); `InvalidBounds`: the
     * options (`fillet_full_round`). The model is not modified.
     */
    template <std::floating_point T>
    [[nodiscard]] auto full_round_sets(const Model<T> &m, SolidId s, std::span<const FaceId> faces1, std::span<const FaceId> middle,
                                       std::span<const FaceId> faces2, const FilletOptions<T> &o = {}) -> BuildResult<std::array<std::vector<FaceId>, 3>>
    {
        const std::string op = "full_round_sets";
        return blend_detail::without_reason(fillet_detail::guarded(op, [&] {
            const std::array<std::span<const FaceId>, 3> given{faces1, middle, faces2};
            full_round_detail::check_given(m, s, given, o, op);
            const blend_detail::SolidView<T> sv{m, s};
            std::array<std::vector<FaceId>, 3> r;
            std::array<std::set<FaceId>, 3> f;
            for (std::size_t k = 0; k < 3; ++k)
                for (auto g : given[k])
                    if (f[k].insert(g).second)
                        r[k].push_back(g);
            // the sets checked before they are completed (an action of an interface answered at
            // once, code review of PR 7b): a face in two sets; a side with no edge with the middle;
            // both sides on one flank
            using fillet_detail::refuse;
            constexpr std::array<const char *, 3> name{"faces1", "middle", "faces2"};
            for (std::size_t k = 0; k < 3; ++k)
                for (std::size_t l = k + 1; l < 3; ++l)
                    for (auto g : f[k])
                        if (f[l].contains(g))
                            refuse<T>(BuildErrc::InvalidId, op, std::format("a face given in {} and in {} (a face is in one set)", name[k], name[l]), {g});
            for (std::size_t k : {std::size_t{0}, std::size_t{2}})
            {
                const bool meets = std::ranges::any_of(f[k], [&](FaceId g) {
                    return std::ranges::any_of(m.face(g).wires, [&](WireId w) {
                        return std::ranges::any_of(m.wire(w).coedges, [&](const CoEdge<T> &ce) {
                            return std::ranges::any_of(sv.users(ce.edge), [&](FaceId h) { return f[1].contains(h); });
                        });
                    });
                });
                if (!meets)
                    refuse<T>(BuildErrc::InvalidId, op,
                              std::format("no face of {} has an edge with the middle given (the sides: the faces on either side of the middle, next to it)", name[k]),
                              std::vector<ShapeId>(r[k].begin(), r[k].end()));
            }
            if (const auto x = full_round_detail::one_flank(m, sv, f[0], f[1], f[2], o.angular_tol, true))
                refuse<T>(BuildErrc::InvalidId, op, full_round_detail::one_flank_refusal, {(*x)[0], (*x)[1]});
            // (until nothing is added: a face added may hold the next)
            for (bool grew = true; grew;)
            {
                grew = false;
                const auto add = full_round_detail::missing_faces(m, sv, f, o.tol, o.angular_tol);
                for (std::size_t k = 0; k < 3; ++k)
                    for (auto g : add[k])
                        if (f[k].insert(g).second)
                            r[k].push_back(g), grew = true;
            }
            return r;
        }));
    }

    template <std::floating_point T>
    [[nodiscard]] auto full_round_sets(const Model<T> &m, SolidId s, const std::vector<FaceId> &faces1, const std::vector<FaceId> &middle,
                                       const std::vector<FaceId> &faces2, const FilletOptions<T> &o = {}) -> BuildResult<std::array<std::vector<FaceId>, 3>>
    {
        return full_round_sets(m, s, std::span<const FaceId>{faces1}, std::span<const FaceId>{middle}, std::span<const FaceId>{faces2}, o);
    }

    /**
     * @brief The solid `s` with its face `middle` replaced by the full round fillet tangent to it
     * and to its neighbours `faces1` and `faces2` (file header; stage 8, § 3 of
     * `docs/sources/design/brep_palier8_face_blends.md`, PR 3: `brep8_pr03_full_round.md`, PR 4:
     * `brep8_pr04_full_round_loops.md`): a new
     * solid, `s` unchanged. The radius is not given: it is that of the ball touching the three
     * faces, at each station along the middle face (half the width of a rib with parallel
     * flanks).
     *
     * The middle face is taken away; `faces1` and `faces2` are cut along the contacts of the
     * ball, the faces at the ends of the middle face (each next to it and to both sides) along
     * the curve where they meet the fillet. Each side and the middle may be a set of faces joined
     * tangentially (PR 7: `brep8_pr07_full_round_face_sets.md`), each holding its whole tangent
     * chain along the middle; the guide is then a chain of edges, and the fillet one face per
     * piece where the faces holding the contacts are the same (merged where they lie on one
     * primitive). With one face each, the same face on both sides (a blade of one patch) is split
     * between its two edges with the middle face and merged again. A middle
     * face round a loop (the rim of a disc, the bottom of a groove round a shaft) has no end face.
     * Sets of faces round a loop (PR 7b: `brep8_pr07b_full_round_chain_loops.md`; the top of a wall
     * whose edge is a stadium, the rim of a plate with rounded corners, the rim of a disc in two
     * halves) make a guide without ends, from the first vertex of its first edge: every vertex a
     * joint, the last piece joined to the first, the fillets on one primitive merged across the
     * start too; a side closed by its seam along the middle (the end of a tube whose other flank is
     * in faces) is taken first, the loop starting on its seam. Round a loop whose two sides close across seams that the contacts cross at different stations
     * (the end of a tube whose walls have their seams turned; PR 5: `brep8_pr05_full_round_seam.md`),
     * the loop starts where the contact of the first side (`faces1`) crosses its seam and the seam of
     * the second side is moved there on the copy, that side built again on it (`full_round_geometry`,
     * without a copy, refuses such seams). The second side must then be a band between its edge with
     * the middle face and one other closed edge: otherwise refused (`NonGeneric`, naming it, "not a
     * band"), advising to give it first when the first side is a band (its seam is then the one
     * moved), to align the seams of the sides otherwise.
     *
     * Refused (`InvalidId`): a side or the middle empty, a face dead or not of the solid, a face
     * both a side and the middle, a middle face with no edge with a side, the faces of a side not
     * joined tangentially. `InvalidBounds`: a conic or G2 section, setbacks, tolerances not
     * positive. `NonGeneric`: a set stopping inside a tangent chain (the message names the faces to
     * add to each set), a middle whose faces meet at a ridge (fillet its edges instead), sets of
     * faces round a loop along closed edges with both sides, a middle whose edges with one side go
     * round a loop and with the other not, the same face on both sides with sets of faces (not
     * handled yet), an end of the middle in several faces, some tangent to a side, that are not one
     * rounded end (the faces named), or that do not cut the fillet in turn, no ball touching the
     * three faces (fillet the two edges of the middle face instead), a contact out of its face,
     * balls that nest, an end face that does not cut the fillet, a face more curved toward the
     * ball than the ball at its contact (across or along: folding), an end face tangent to one side
     * only, a rounded end the last ball does not touch along a circle on it, a middle face with
     * holes or narrowing to a point (not handled). On failure the model is left as it was.
     *
     * An end face tangent to both sides (the half cylinder at the end of a stadium rib, PR 6) is
     * a rounded end: the fillet ends there on the section of its last ball, centred on the axis of
     * that face, closed by the face of the sphere of that ball (`EdgeBlend::caps`); the end face is
     * cut along the circle where the ball touches it. An end may be in several faces (PR 7c), kept as
     * they are: a rounded end in pieces, the circle cut between them (`BlendCap::pieces`); a flat
     * end in pieces, a chamfered end, a prow, each face cutting the fillet in turn. `o.stop` is asked at the stop points of the
     * blend the full round is built on (not during the march of its geometry): true stops it
     * (`Cancelled`, the model as it was).
     */
    template <std::floating_point T>
    [[nodiscard]] auto fillet_full_round(Model<T> &m, SolidId s, std::span<const FaceId> faces1, std::span<const FaceId> middle, std::span<const FaceId> faces2,
                                         const FilletOptions<T> &o = {}) -> BuildResult<SolidId>
    {
        const std::string op = "fillet_full_round";
        // sets of faces: a chain of guides (PR 7); a face given twice counted once (code review of PR 7)
        auto distinct = [](std::span<const FaceId> fs) {
            std::vector<FaceId> r;
            for (auto f : fs)
                if (!std::ranges::contains(r, f))
                    r.push_back(f);
            return r;
        };
        const auto d1 = distinct(faces1), dm = distinct(middle), d2 = distinct(faces2);
        // (a rounded end in pieces at a looser angular_tol: said so, finishing pass of PR 7c)
        auto turned = [&](BuildResult<SolidId> r) {
            if (!r)
                full_round_detail::turned_end(m, s, r.error(), {faces1, middle, faces2}, o);
            return r;
        };
        if (d1.size() != 1 || dm.size() != 1 || d2.size() != 1)
            return turned(full_round_detail::given_faults(
                m, {faces1, middle, faces2},
                full_round_detail::full_round_reason(blend_detail::guarded(m, op, [&] { return full_round_detail::chain_round(m, s, faces1, middle, faces2, o, op); }))));
        faces1 = std::span<const FaceId>{d1}, middle = std::span<const FaceId>{dm}, faces2 = std::span<const FaceId>{d2};
        return turned(full_round_detail::given_faults(m, {faces1, middle, faces2}, full_round_detail::full_round_reason(blend_detail::guarded(m, op, [&] {
            const auto q = full_round_detail::setup(m, s, faces1, middle, faces2, o, op);
            const auto size = detail::arena_size(m);
            detail::ShapeCopier<T> copier{m, Placement<T>{}};
            // (what a nearly tangent end would need to be a rounded end, for the refusal of its free end)
            std::array<std::optional<full_round_detail::CapMeasure<T>>, 2> nears;
            try
            {
                // the copy with the middle face collapsed onto the guide, then the blend of the guide
                const auto ns = std::get<SolidId>(copier.copy(ShapeId{s}));
                auto qc = q;
                for (auto &g : qc.f)
                    g = copier.copy(g);
                for (auto &e : qc.guide)
                    e = copier.copy(e);
                for (auto &run : qc.ends)
                    for (auto &e : run)
                        e = copier.copy(e);
                // one face on both sides: split on the copy between its two edges with M, a piece
                // on each side, merged again on the result
                std::array<point<T, 3>, 2> cut_ends{};
                if (q.one)
                {
                    const auto sp = full_round_detail::split_between(m, ns, qc, o.tol, op);
                    qc.f[0] = sp.pieces[0], qc.f[2] = sp.pieces[1];
                    cut_ends = sp.ends;
                }
                // two closed sides whose seams the contacts cross apart: the seam of F2 moved (PR 5)
                full_round_detail::SeamMove<T> mv;
                const auto g0 = full_round_detail::geometry(m, q, o, op, &mv, &nears);
                if (mv.wanted)
                    full_round_detail::move_seam(m, ns, qc, mv, o.tol, op);
                full_round_detail::collapse(m, ns, qc);
                const std::array<EdgeId, 1> edges{qc.guide[0]};
                auto r = blend_detail::blend(
                    m, ns, std::span<const EdgeId>{edges},
                    [&](SolidId, EdgeId e, detail::ShapeCopier<T> &c, const FilletOptions<T> &oe) {
                        // (the geometry on the solid given; its faces and its edge those of the copy blended;
                        // the contact on a side whose seam moved in its parameters)
                        // (computed once, with the plan, for the options given; again for others)
                        // (every option the geometry reads: a new one read there goes here too, code review of PR 5)
                        const bool same = full_round_detail::same_geometry_options(oe, o);
                        full_round_detail::SeamMove<T> mv2;
                        auto g = same ? g0 : full_round_detail::geometry(m, q, oe, op, &mv2);
                        g.edge = e;
                        g.contacts[0].face = c.copy(qc.f[0]);
                        g.contacts[1].face = c.copy(qc.f[2]);
                        for (auto &cap : g.caps)
                        {
                            cap.face = c.copy(copier.copy(cap.face));
                            for (auto &pc : cap.pieces)
                                pc.face = c.copy(copier.copy(pc.face));
                        }
                        return g;
                    },
                    o, op, true);
                if (q.one)
                    full_round_detail::merge_pieces(m, r, *m.face(q.f[0]).surface, classify_detail::face_uv_box(m, q.f[0]), cut_ends, o.tol, op);
                // what `check` sees on the faces made, with its own tolerances (code review of PR 7b)
                full_round_detail::refuse_made_faults(m, s, ns, r, op);
                boolean_detail::erase_shape(m, ShapeId{ns});
                boolean_detail::erase_unused(m, size[1], size[0]);
                return r;
            }
            catch (const BuildFailure &e)
            {
                auto err = detail::to_originals(e.error(), {&copier});
                full_round_detail::nearly_tangent_end(err, q, nears, o, op);
                full_round_detail::runs_off(m, s, err, std::array<std::set<FaceId>, 3>{{{q.f[0]}, {q.f[1]}, {q.f[2]}}}, o);
                throw BuildFailure(err);
            }
        }))));
    }

    template <std::floating_point T>
    [[nodiscard]] auto fillet_full_round(Model<T> &m, SolidId s, const std::vector<FaceId> &faces1, const std::vector<FaceId> &middle,
                                         const std::vector<FaceId> &faces2, const FilletOptions<T> &o = {}) -> BuildResult<SolidId>
    {
        return fillet_full_round(m, s, std::span<const FaceId>{faces1}, std::span<const FaceId>{middle}, std::span<const FaceId>{faces2}, o);
    }
}
