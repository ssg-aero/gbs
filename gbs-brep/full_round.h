#pragma once
/**
 * @file full_round.h
 * @brief Full round fillets (stage 8, `docs/sources/design/brep_palier8_face_blends.md`, § 3;
 * PR 3: `docs/sources/design/brep8_pr03_full_round.md`, PR 4: `brep8_pr04_full_round_loops.md`,
 * PR 6: `brep8_pr06_rounded_end.md`):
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
 * **One face on both sides** (F1 = F2: a blade of one patch lofted from open sections, a U swept
 * from one curve): the face meets M along two edges, the guide the first. On the copy it is split
 * along the isoparametric line halfway between them (`split_between`: both edges isoparametric
 * in one direction), from where that line crosses the contour of the face to where it crosses it
 * again (an end cut obliquely, the root of a blade fused to its hub), a piece on each side; the
 * pieces are merged again on the result and the edges the cut split joined back at its ends
 * (`merge_pieces`): the result has the faces and the edges of the solid given. Refused: a face
 * closing on itself across a seam, a line crossing the contour other than twice.
 *
 * Refused (`InvalidId`): a face dead or not of the solid, a face both a side and the middle, a
 * middle face that has no edge with a side (or not two with a face on both sides). Refused
 * (`InvalidBounds`): a section other than the arc of circle, setbacks, tolerances not positive.
 * Refused (`NonGeneric`): sides or a middle of several faces, a middle face with holes, meeting a
 * side along several edges, narrowing to a point, with several faces at an end (a rounded end of
 * several faces: unify them first, `unify_faces`), or ending on a face tangent to one side only,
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
#include <cmath>
#include <format>
#include <map>
#include <memory>
#include <numbers>
#include <optional>
#include <set>
#include <span>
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
            std::array<FaceId, 2> end_face;             ///< the end face at each end (none: a loop)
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

        /// What a nearly tangent end face would need to be a rounded end (`cap_of` measuring only): the largest gap and turn, the radius of the ball.
        template <std::floating_point T>
        struct CapMeasure
        {
            T gap{}, turn{}, radius{};
        };

        /**
         * The faces given checked, the guide and the ends of the middle face (file header for
         * the refusals).
         */
        template <std::floating_point T>
        auto setup(const Model<T> &m, SolidId s, std::span<const FaceId> faces1, std::span<const FaceId> middle, std::span<const FaceId> faces2,
                   const FilletOptions<T> &o, const std::string &op) -> Setup<T>
        {
            using fillet_detail::refuse;
            if (!m.alive(s))
                refuse<T>(BuildErrc::InvalidId, op, "dead or invalid solid", {s});
            for (const auto &fs : {faces1, middle, faces2})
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
            for (const auto &fs : {faces1, middle, faces2})
                for (auto g : fs)
                    if (!sv.uses.contains(g))
                        refuse<T>(BuildErrc::InvalidId, op, "a face given that is not a face of the solid", {g});
            if (faces1.size() != 1 || middle.size() != 1 || faces2.size() != 1)
                blend_detail::refuse<T>(op, "sides or a middle of several faces (not handled yet): one face on each side and one in the middle");
            Setup<T> q;
            q.f = {faces1.front(), middle.front(), faces2.front()};
            if (q.f[0] == q.f[1] || q.f[1] == q.f[2])
                refuse<T>(BuildErrc::InvalidId, op, "a face given both as a side and as the middle face", {q.f[1]});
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
                return us.size() == 2 ? (us[0] == q.f[1] ? us[1] : us[0]) : FaceId{};
            };
            for (const auto &run : q.ends)
            {
                if (std::ranges::all_of(run, [&](EdgeId e) { return m.edge(e).degenerate; }))
                    blend_detail::refuse<T>(op, "a middle face narrowing to a point (its sides meet at an end of it: not handled; fillet_faces takes such a face)",
                                            {q.f[1]});
                // (one end face met along several edges: an arc of the top split by a vertex, a
                // rounded end unified from two faces; one end all the same)
                const bool one_face = std::ranges::all_of(run, [&](EdgeId e) { return end_of(e).valid() && end_of(e) == end_of(run.front()); });
                if (run.size() != 1 && !one_face)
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
                    if (rounded)
                        blend_detail::refuse<T>(op,
                                                "a rounded end of several faces (not handled): unify them first (unify_faces); the faces that lie on "
                                                "one surface then make one face, a rounded end if it is tangent to both sides",
                                                std::move(faces));
                    blend_detail::refuse<T>(op, "several faces at an end of the middle face (a rib ending in a prow: not handled)", {q.f[1]});
                }
            }
            // an end face tangent to both sides where they meet it at the end of M: a rounded end
            // (the half cylinder at the end of a rib, PR 6: the full round closed by the sphere of
            // its last ball); tangent to one only, refused
            for (std::size_t k = 0; k < 2; ++k)
            {
                const FaceId end = end_of(q.ends[k].front());
                q.end_face[k] = end;
                if (!end.valid())
                    continue;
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
         * at t* and that arc). `ball(t)`: the ball of the station at t.
         */
        template <std::floating_point T, typename BallAt>
        auto cap_of(const Model<T> &m, const Setup<T> &q, const EdgeBlend<T> &rb, std::size_t k, const Curve<T, 3> &guide, BallAt &&ball, const FilletOptions<T> &o,
                    const std::string &op, CapMeasure<T> *measure = nullptr) -> BlendCap<T>
        {
            using fillet_detail::unit;
            constexpr T pi = std::numbers::pi_v<T>;
            const T tol = o.tol;
            const FaceId end = q.end_face[k];
            const auto &run = q.ends[k];
            const auto &g1 = m.edge(q.guide[0]), &g2 = m.edge(q.guide[1]);
            const VertexId w1 = k == 0 ? g1.v1 : g1.v2;
            // (the vertex of the other edge of M at that end)
            VertexId w2;
            for (const VertexId x : {g2.v1, g2.v2})
                if (std::ranges::any_of(run, [&](EdgeId e) { return m.edge(e).v1 == x || m.edge(e).v2 == x; }))
                    w2 = x;
            if (!w2.valid())
                blend_detail::refuse<T>(op, "a rounded end whose edges with the middle face do not join its edges with the sides (not handled)", {q.f[1], end});
            const std::array<EdgeId, 2> side{other_edge_at(m, end, run, w1), other_edge_at(m, end, run, w2)};
            if (!side[0].valid() || !side[1].valid())
                blend_detail::refuse<T>(op, "a rounded end without edges with the sides (not handled)", {q.f[1], end});
            const T t_end = k == 0 ? g1.u1 : g1.u2;
            // t*: the contact on F1 crossing the edge between E and F1
            const auto &es = m.edge(side[0]);
            const auto start = fillet_detail::edge_point(es, rb.contacts[0].curve->value(t_end));
            const auto x = blend_detail::crossing(*rb.contacts[0].curve, *es.curve, t_end, start[0], tol);
            if (!x || !((*x)[0] >= rb.a && (*x)[0] <= rb.b))
                blend_detail::refuse<T>(op,
                                        "a rounded end whose edge with the first side the contact of the full round does not cross (not handled); "
                                        "fillet the edges of the middle face instead, at a radius under half its width",
                                        {q.f[1], end, side[0]});
            // (the contact crossing that edge beyond its ends: the end face higher, or lower, than the ball there)
            if (const T eps = T(1e-9) * (es.u2 - es.u1); !((*x)[1] >= es.u1 - eps && (*x)[1] <= es.u2 + eps))
                blend_detail::refuse<T>(op,
                                        "the circle where the last ball touches the end face leaves it (the end face ends higher or lower than the ball "
                                        "there); fillet the edges of the middle face instead, at a radius under half its width",
                                        {q.f[1], end});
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
                                        {q.f[1], end, q.f[2]});
            // the circle through P1 and P2, tangent at P1 to E across its edge with F1
            const auto te = unit(es.curve->value(fillet_detail::edge_point(es, P1)[0], 1));
            const auto tc = unit(cross(unit(P1 - C), te));
            auto nc = cross(tc, P2 - P1);
            if (!(norm(nc) > T(1e-9) * (T(1) + norm(P2 - P1))))
                blend_detail::refuse<T>(op, "a rounded end whose contacts on the sides are aligned with the end face", {q.f[1], end});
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
            const auto &srf = *m.face(end).surface;
            constexpr int na = 10;
            std::array<std::array<T, 3>, na + 1> ys;
            T turn{};
            for (int i = 0; i <= na; ++i)
            {
                const auto X = arc->value(th * T(i) / T(na));
                ys[std::size_t(i)] = extrema_surf_pnt(srf, X, tol / T(100), std::array<std::size_t, 2>{10, 10});
                const auto &y = ys[std::size_t(i)];
                cap.deviation = std::max(cap.deviation, y[2]);
                turn = std::max(turn, norm(cross(normal_direction(srf, y[0], y[1]), unit(X - C))));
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
                                        {q.f[1], end});
            if (!measure && !(turn <= o.angular_tol))
                blend_detail::refuse<T>(op,
                                        std::format("a rounded end the last ball does not touch along a circle: the end face turns from the ball by a sine up "
                                                    "to {:.3g}, over angular_tol = {:.3g}; ",
                                                    turn, o.angular_tol) +
                                            advice("angular_tol", turn, turn <= nearly_tangent<T>),
                                        {q.f[1], end});
            for (int i = 1; i < na; ++i)
                if (classify(m, end, point<T, 2>{ys[std::size_t(i)][0], ys[std::size_t(i)][1]}, tol) == Location::Out)
                    blend_detail::refuse<T>(op,
                                            "the circle where the last ball touches the end face leaves it (the end face ends higher or lower than the ball "
                                            "there); fillet the edges of the middle face instead, at a radius under half its width",
                                            {q.f[1], end});
            if (measure)
                return cap;
            cap.arc = arc;
            {
                Edge<T> tmp;
                tmp.curve = arc;
                tmp.u1 = T(0), tmp.u2 = th;
                MakeFaceOptions<T> mo;
                // (the circle may be off E within tol: a rounded end tangent within angular_tol only;
                // the edge as loose as that, `cap.deviation`)
                mo.pcurve_tol = std::max(tol / T(10), T(2) * cap.deviation);
                mo.n_samples_max = 8193;
                const auto fit = project_pcurve(tmp, srf, surface_closure(srf, tol), std::optional<point<T, 2>>{}, mo);
                if (!fit)
                    blend_detail::refuse<T>(op, "the circle where the last ball touches the end face has no pcurve on it within the tolerance", {q.f[1], end});
                cap.on_face = fit->pcurve;
                cap.deviation = std::max(cap.deviation, fit->deviation);
            }
            // the sphere, framed as the lunes: x toward the middle of both arcs, z across P1 P2;
            // its poles and its seam off the cap (ahead of the plane of the section, on the side
            // of M of the plane of the circle)
            const auto sec = fillet_detail::circle3(P1, PM, P2);
            if (!sec)
                blend_detail::refuse<T>(op, "the contacts of the last ball of a rounded end are aligned", {q.f[1], end});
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
                blend_detail::refuse<T>(op, "the sphere of a rounded end cannot be framed clear of its poles (not handled)", {q.f[1], end});
            cap.sphere = std::make_shared<SphericalSurface<T>>(r, ax2<T, 3>{C, zs, xs}, std::array<T, 4>{-pi, pi, -pi / T(2), pi / T(2)});
            return cap;
        }

        /**
         * The geometry of the full round of the setup q (file header): an `EdgeBlend` on the
         * parameter of the guide, its contacts on F1 and F2, its spine the centres of the balls.
         * `move`: where given, two closed sides whose seams the contacts cross at different
         * stations are not refused: the seam of one is to be moved (`SeamMove`), its contact given
         * on its surface over the moved parameters; without it (`full_round_geometry`), refused.
         */
        template <std::floating_point T>
        auto geometry(const Model<T> &m, const Setup<T> &q, const FilletOptions<T> &o, const std::string &op, SeamMove<T> *move = nullptr,
                      std::array<std::optional<CapMeasure<T>>, 2> *nears = nullptr) -> EdgeBlend<T>
        {
            if (move)
                *move = SeamMove<T>{};
            using fillet_detail::unit;
            const EdgeId eid = q.guide[0];
            const auto &ed = m.edge(eid), &ed2 = m.edge(q.guide[1]);
            const T tol = o.tol;
            const T sgn = q.convex ? T(-1) : T(1);
            std::array<T, 3> sign{};
            for (std::size_t k = 0; k < 3; ++k)
                sign[k] = sgn * (q.side[k].orient == Orientation::Forward ? T(1) : T(-1));
            auto no_ball = [&] [[noreturn]] () {
                blend_detail::refuse<T>(op,
                                        "no ball touches the three faces at a station of the middle face (sides that part from it, or a middle face too wide "
                                        "for them): fillet its two edges with the sides instead",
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
                if (!(k > ed.u1 && k < ed.u2))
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
            const T tm = (ed.u1 + ed.u2) / T(2);
            const auto x0 = seed(tm, {q.side[0].surface.get(), q.side[1].surface.get(), q.side[2].surface.get()});
            const T r0 = x0[9];
            const T width = norm(q.side[1].surface->value(x0[2], x0[3]) - ed.curve->value(tm)) * T(2);

            // ---- the supports and the guide, continued past the ends of the middle face: by the
            // extension, and as far as the other edge of M runs past the ends of the guide (an
            // oblique end, the guide on its short side)
            T overhang{};
            for (const bool start : {true, false})
            {
                const T u = start ? ed.u1 : ed.u2;
                const auto out = (start ? T(-1) : T(1)) * unit(ed.curve->value(u, 1));
                const VertexId w = (start == q.same) ? ed2.v1 : ed2.v2;
                overhang = std::max(overhang, (m.vertex(w).pnt - ed.curve->value(u)) * out);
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
            const T v1 = norm(ed.curve->value(ed.u1, 1)), v2 = norm(ed.curve->value(ed.u2, 1));
            T a = std::max(lo, ed.u1 - ext / v1), b = std::min(hi, ed.u2 + ext / v2);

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
                const T end = up ? ed.u2 : ed.u1, limit = up ? b : a;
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
            constexpr int ns = 64;
            auto at = [&](int i) { return i == 0 ? a : i == ns ? b : a + (b - a) * T(i) / T(ns); };
            // the balls nest where the radius varies faster than the centre moves: no envelope there
            for (int i = 0; i < ns; ++i)
            {
                const auto b0 = ball_of(raw(at(i))), b1 = ball_of(raw(at(i + 1)));
                if (!(std::abs(b1.r - b0.r) < norm(b1.c - b0.c) * (T(1) - T(1e-6))))
                    blend_detail::refuse<T>(op,
                                            "the balls of the full round nest (the middle face narrows or widens faster than the ball moves along it): "
                                            "fillet its two edges with the sides instead",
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
            rb.t1 = q.closed ? a : ed.u1, rb.t2 = q.closed ? b : ed.u2;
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
                            auto minor = [&](const point<T, 3> &p) { const auto w = p - (pr.o + pr.R * e); return std::atan2(w * pr.z, w * e); };
                            // (the contact with M continuous from station to station: atan2 jumps at pi, the bottom of a groove)
                            T vm = minor(x.p[1]);
                            if (i > 0)
                                vm += T(2) * pi * std::round((vm_first - vm) / (T(2) * pi));
                            else
                                vm_first = vm;
                            for (std::size_t k : {std::size_t{0}, std::size_t{2}})
                            {
                                T v = minor(x.p[k]);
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
        return blend_detail::without_reason(fillet_detail::guarded(op, [&] {
            const std::array<FaceId, 1> f1{face1}, fm{middle}, f2{face2};
            const auto q = full_round_detail::setup(m, s, std::span<const FaceId>{f1}, std::span<const FaceId>{fm}, std::span<const FaceId>{f2}, o, op);
            return full_round_detail::geometry(m, q, o, op);
        }));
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
     * the curve where they meet the fillet. One face on each side and one in the middle (the
     * sets of faces of `fillet_faces` are not handled yet); the same face on both sides (a blade
     * of one patch) is split between its two edges with the middle face and merged again. A middle
     * face round a loop (the rim of a disc, the bottom of a groove round a shaft) has no end face.
     * Round a loop whose two sides close across seams that the contacts cross at different stations
     * (the end of a tube whose walls have their seams turned; PR 5: `brep8_pr05_full_round_seam.md`),
     * the loop starts where the contact of the first side (`faces1`) crosses its seam and the seam of
     * the second side is moved there on the copy, that side built again on it (`full_round_geometry`,
     * without a copy, refuses such seams). The second side must then be a band between its edge with
     * the middle face and one other closed edge: otherwise refused (`NonGeneric`, naming it, "not a
     * band"), advising to give it first when the first side is a band (its seam is then the one
     * moved), to align the seams of the sides otherwise.
     *
     * Refused (`InvalidId`): a side or the middle empty, a face dead or not of the solid, a face
     * both a side and the middle, a middle face with no edge with a side. `InvalidBounds`: a
     * conic or G2 section, setbacks, tolerances not positive. `NonGeneric`: no ball touching the
     * three faces (fillet the two edges of the middle face instead), a contact out of its face,
     * balls that nest, an end face that does not cut the fillet, a face more curved toward the
     * ball than the ball at its contact (across or along: folding), an end face tangent to one side
     * only, a rounded end the last ball does not touch along a circle on it, a middle face with
     * holes or narrowing to a point (not handled). On failure the model is left as it was.
     *
     * An end face tangent to both sides (the half cylinder at the end of a stadium rib, PR 6) is
     * a rounded end: the fillet ends there on the section of its last ball, centred on the axis of
     * that face, closed by the face of the sphere of that ball (`EdgeBlend::caps`); the end face is
     * cut along the circle where the ball touches it. `o.stop` is asked at the stop points of the
     * blend the full round is built on (not during the march of its geometry): true stops it
     * (`Cancelled`, the model as it was).
     */
    template <std::floating_point T>
    [[nodiscard]] auto fillet_full_round(Model<T> &m, SolidId s, std::span<const FaceId> faces1, std::span<const FaceId> middle, std::span<const FaceId> faces2,
                                         const FilletOptions<T> &o = {}) -> BuildResult<SolidId>
    {
        const std::string op = "fillet_full_round";
        return blend_detail::without_reason(blend_detail::guarded(m, op, [&] {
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
                        const auto &ia = oe.intersect, &ib = o.intersect;
                        const bool same = oe.tol == o.tol && oe.approx_tol == o.approx_tol && oe.angular_tol == o.angular_tol && oe.extension == o.extension &&
                                          ia.tol == ib.tol && ia.angular_tol == ib.angular_tol && ia.max_pairs == ib.max_pairs && ia.closed_forms == ib.closed_forms &&
                                          ia.max_turn == ib.max_turn;
                        full_round_detail::SeamMove<T> mv2;
                        auto g = same ? g0 : full_round_detail::geometry(m, q, oe, op, &mv2);
                        g.edge = e;
                        g.contacts[0].face = c.copy(qc.f[0]);
                        g.contacts[1].face = c.copy(qc.f[2]);
                        for (auto &cap : g.caps)
                            cap.face = c.copy(copier.copy(cap.face));
                        return g;
                    },
                    o, op, true);
                if (q.one)
                    full_round_detail::merge_pieces(m, r, *m.face(q.f[0]).surface, classify_detail::face_uv_box(m, q.f[0]), cut_ends, o.tol, op);
                boolean_detail::erase_shape(m, ShapeId{ns});
                boolean_detail::erase_unused(m, size[1], size[0]);
                return r;
            }
            catch (const BuildFailure &e)
            {
                auto err = detail::to_originals(e.error(), {&copier});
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
                            if (const auto &cm = nears[k]; cm && cm->gap <= full_round_detail::nearly_tangent<T> * cm->radius)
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
                throw BuildFailure(err);
            }
        }));
    }

    template <std::floating_point T>
    [[nodiscard]] auto fillet_full_round(Model<T> &m, SolidId s, const std::vector<FaceId> &faces1, const std::vector<FaceId> &middle,
                                         const std::vector<FaceId> &faces2, const FilletOptions<T> &o = {}) -> BuildResult<SolidId>
    {
        return fillet_full_round(m, s, std::span<const FaceId>{faces1}, std::span<const FaceId>{middle}, std::span<const FaceId>{faces2}, o);
    }
}
