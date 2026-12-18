#pragma once
/**
 * @file stl.h
 * @brief STL files of a triangle mesh, binary and ASCII: read, written, and their zones (named
 * groups of triangles), with the nodes shared by two zones the same to the bit.
 *
 * A zone is a run of triangles of the mesh, faces[first, first + count), in order; together they
 * cover the faces. No zone: one zone without a name.
 *
 * Writing (`write_stl`): the triangles of a `PolygonMesh` (lines and points refused: STL has
 * none), each coordinate depending on its vertex only (the same float in the binary form, the
 * same shortest exact decimal in the ASCII form, `append_real`), so two triangles, two zones,
 * write their common nodes identical. A triangle two corners of which are written at the same
 * point (two vertices rounded to the same float) is dropped; its neighbour across the side so
 * squashed has the same two corners and is dropped too, so the sides of a closed mesh stay each
 * used once in each sense (`open_sides` 0 on reading). The binary form is faithful only while the
 * vertices stay distinct in single precision: two vertices that round to the same floats are one
 * node once read, and where they share no triangle (the two sides of a thin part far from the
 * origin) the mesh read may have sides of more than two triangles. The vertices written at the
 * point of another distinct one are counted (`StlWriteOptions::merged`), neighbours included, not
 * refused; the file is faithful while it is 0. The ASCII form writes the exact decimal of each coordinate and
 * merges nothing. The normal of a facet is that of its corners in T, zero if they are aligned.
 * - ASCII: one `solid <name>` ... `endsolid <name>` block per zone, one after the other (the
 *   convention of the CFD tools); a zone without a name takes that of the options.
 * - binary: an 80-byte header "binary STL <name>" (never "solid" first: readers would take it for
 *   ASCII), the count, 50 bytes per triangle, little endian whatever the host. The format has no
 *   zones: they are lost, or with `attribute_zones` the 16-bit attribute of each triangle holds the
 *   index of its zone (their names are not written).
 *
 * Reading (`read_stl`): binary if the size is 84 + 50 n, n the count at bytes 80 to 83 (a binary
 * file may start with "solid"); otherwise ASCII if its first word is `solid`; otherwise refused.
 * A file that starts with "solid" but holds bytes no text holds in its first 84 (the header and
 * the count of a binary file of a wrong size; the count of fewer than 2^24 triangles has a zero
 * byte) is refused as a binary one, with the size its count asks for; no trailing byte is accepted. The
 * words quoted in a message have their bytes that are not printable UTF-8 escaped (`\xNN`).
 * The ASCII keywords are read whatever their case, blanks and line ends (`\n`, `\r\n`, `\r`)
 * free, a UTF-8 byte order mark skipped; a zone per `solid` block, its name the rest of its line.
 * The vertices are welded where their three coordinates are equal (-0 and 0 equal): never two
 * distinct nodes merged. A triangle two corners of which are welded is dropped and counted. The
 * normal of the file is not kept, it is counted where it is against the order of the corners
 * (`flipped`). The report (`StlReport`) says what the mesh is: its open sides, its sides shared by
 * more than two triangles, and the sides common to each two zones.
 */
#include <gbs-io/obj.h>
#include <gbs/vecop.ixx>

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <format>
#include <limits>
#include <map>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

namespace gbs::io
{
    /// A zone: the triangles faces[first, first + count) of a mesh.
    struct StlZone
    {
        std::string name;
        std::uint32_t first{}, count{};
        auto operator==(const StlZone &) const -> bool = default;
    };

    /// A triangle mesh and its zones (contiguous, in order, covering all the faces; none: a
    /// single zone without a name).
    template <obj_real T>
    struct StlMesh
    {
        PolygonMesh<T> mesh;
        std::vector<StlZone> zones;
    };

    /// The sides common to the zones a < b (by their index): sides of exactly two triangles, one in
    /// each zone, whatever their senses (two triangles of the same sense, an orientation that does
    /// not agree, make a common side too; it is also counted in `open_sides`).
    struct StlBorder
    {
        std::uint32_t a{}, b{};
        std::size_t sides{};
        auto operator==(const StlBorder &) const -> bool = default;
    };

    /// What a file held, and what its mesh is once welded.
    struct StlReport
    {
        bool binary{};
        std::size_t facets{};       ///< triangles of the file
        std::size_t degenerate{};   ///< dropped: two corners at the same point
        std::size_t open_sides{};   ///< sides not used once in each sense (`brep::open_sides`), on the welded mesh
        std::size_t non_manifold{}; ///< sides of more than two triangles
        std::size_t flipped{};      ///< normal of the file against the order of the corners (not zero)
        std::size_t attributes{};   ///< triangles of a non-zero attribute (binary)
        std::vector<StlBorder> borders;
    };

    /// The mesh of a file, its zones, its report.
    template <obj_real T>
    struct StlRead : StlMesh<T>
    {
        StlReport report;
    };

    struct StlReadOptions
    {
        /// binary: a zone `zone<k>` per value k of the 16-bit attribute, from 0 to the largest in
        /// the file, empty for a value no triangle has: the index of a zone is its value. Not made
        /// for the files whose attribute holds a colour (bit 15 set): one coloured triangle gives
        /// tens of thousands of empty zones.
        bool attribute_zones{false};
    };

    struct StlWriteOptions
    {
        bool binary{true};
        /// binary: the index of its zone in the 16-bit attribute of each triangle.
        bool attribute_zones{false};
        /// the name of the solid (ASCII: also that of a zone without one; binary: in the header).
        std::string_view name{};
        /// if not null, set to the number of triangles dropped (two corners written at the same point).
        std::size_t *dropped{};
        /// if not null, set to the number of vertices of the triangles written whose written point
        /// is that of another vertex distinct from it in T (binary: rounded to the same floats), so
        /// that they are one node once read; 0 in ASCII.
        std::size_t *merged{};
    };

    /// An STL file that cannot be read: the line (ASCII, from 1) or the byte (binary) of the
    /// fault, 0 where neither applies; why (`reason()`, the end of what()).
    class StlError : public TextError
    {
    public:
        std::size_t line{};
        std::size_t offset{};

        StlError(std::string_view source, std::size_t line_, std::size_t offset_, std::string_view reason_)
            : TextError{line_ != 0     ? std::format("{}: line {}: {}", source, line_, reason_)
                        : offset_ != 0 ? std::format("{}: byte {}: {}", source, offset_, reason_)
                                       : std::format("{}: {}", source, reason_),
                        reason_},
              line{line_}, offset{offset_}
        {
        }
    };

    namespace stl_detail
    {
        /// Appends the bytes of x, little endian whatever the host.
        template <typename X>
        void put(std::string &out, X x)
        {
            using U = std::conditional_t<sizeof(X) == 4, std::uint32_t, std::uint16_t>;
            U u;
            std::memcpy(&u, &x, sizeof(X));
            for (std::size_t k = 0; k < sizeof(U); ++k)
                out.push_back(static_cast<char>((u >> (8 * k)) & 0xFF));
        }

        inline auto get_u32(std::string_view s, std::size_t at) -> std::uint32_t
        {
            std::uint32_t x{};
            for (int k = 3; k >= 0; --k)
                x = (x << 8) | static_cast<unsigned char>(s[at + std::size_t(k)]);
            return x;
        }
        inline auto get_f32(std::string_view s, std::size_t at) -> float
        {
            const auto x = get_u32(s, at);
            float f;
            std::memcpy(&f, &x, 4);
            return f;
        }

        /// The coordinates of a corner as written (W: float in binary, T in ASCII), and the normal
        /// of a facet from its corners in T.
        template <typename W, typename T>
        auto as_written(const point<T, 3> &p) -> std::array<W, 3>
        {
            return {static_cast<W>(p[0]), static_cast<W>(p[1]), static_cast<W>(p[2])};
        }

        template <typename T>
        auto facet_normal(const point<T, 3> &a, const point<T, 3> &b, const point<T, 3> &c) -> point<T, 3>
        {
            const auto n = cross(b - a, c - a);
            const T l = norm(n);
            return l > T(0) ? n / l : point<T, 3>{};
        }

        /// The three coordinates after a tag, each in its shortest exact form, with a point as
        /// decimal separator whatever the locale.
        template <typename T>
        void line(std::string &out, std::string_view tag, const point<T, 3> &p)
        {
            out += tag;
            for (T x : p)
            {
                out += ' ';
                append_real(out, double(x));
            }
            out += '\n';
        }

        constexpr bool is_blank(char c) noexcept { return c == ' ' || c == '\t' || c == '\r' || c == '\n' || c == '\f' || c == '\v'; }

        /// The welding key of a coordinate: its bits, -0 as 0.
        template <typename T>
        auto bits(T x)
        {
            if (x == T(0))
                x = T(0);
            if constexpr (sizeof(T) == 4)
                return std::bit_cast<std::uint32_t>(x);
            else
                return std::bit_cast<std::uint64_t>(x);
        }

        template <typename T>
        struct KeyHash
        {
            auto operator()(const std::array<T, 3> &p) const noexcept -> std::size_t
            {
                std::uint64_t h = 0x9E3779B97F4A7C15ull;
                for (const T x : p)
                {
                    h ^= std::uint64_t(bits(x)) + 0x9E3779B97F4A7C15ull + (h << 6) + (h >> 2);
                    h *= 0xBF58476D1CE4E5B9ull;
                }
                return std::size_t(h ^ (h >> 31));
            }
        };
        template <typename T>
        struct KeyEq
        {
            auto operator()(const std::array<T, 3> &a, const std::array<T, 3> &b) const noexcept -> bool
            {
                return bits(a[0]) == bits(b[0]) && bits(a[1]) == bits(b[1]) && bits(a[2]) == bits(b[2]);
            }
        };

        /// Welds the corners of facets into a mesh, drops the degenerate ones, and reports.
        template <obj_real T>
        class Welder
        {
            std::unordered_map<std::array<T, 3>, std::uint32_t, KeyHash<T>, KeyEq<T>> index_;

        public:
            StlRead<T> out;
            std::vector<std::uint32_t> zone_of; ///< per kept triangle

            /// The index of a corner, a new vertex if it is new; false past the vertices a mesh holds.
            auto vertex(const std::array<T, 3> &p, std::uint32_t &i) -> bool
            {
                auto &v = out.mesh.vertices;
                const auto [it, added] = index_.try_emplace(p, static_cast<std::uint32_t>(v.size()));
                if (added)
                {
                    if (v.size() >= obj_detail::max_vertices)
                        return false;
                    v.push_back(point<T, 3>{p[0], p[1], p[2]});
                }
                i = it->second;
                return true;
            }

            /// A facet of the file; false past the vertices a mesh holds.
            auto facet(const std::array<std::array<T, 3>, 3> &c, const std::array<T, 3> &normal, std::uint32_t zone) -> bool
            {
                ++out.report.facets;
                std::array<std::uint32_t, 3> t{};
                for (std::size_t k = 0; k < 3; ++k)
                    if (!vertex(c[k], t[k]))
                        return false;
                if (t[0] == t[1] || t[1] == t[2] || t[2] == t[0])
                {
                    ++out.report.degenerate;
                    return true;
                }
                const auto &V = out.mesh.vertices;
                const auto n = cross(V[t[1]] - V[t[0]], V[t[2]] - V[t[0]]);
                const T d = n[0] * normal[0] + n[1] * normal[1] + n[2] * normal[2];
                if (d < T(0))
                    ++out.report.flipped;
                out.mesh.faces.push_back(t);
                zone_of.push_back(zone);
                return true;
            }

            /// The sides of the welded mesh: open, of more than two triangles, common to two zones.
            void report()
            {
                auto &r = out.report;
                const auto key = [](std::uint32_t a, std::uint32_t b) { return (std::uint64_t{a} << 32) | b; };
                struct Side
                {
                    int sense{};          // +1 for a < b, -1 for the reverse
                    std::uint32_t uses{}; // triangles
                    std::uint32_t z0{}, z1{};
                };
                std::unordered_map<std::uint64_t, Side> sides;
                sides.reserve(out.mesh.faces.size() * 2);
                for (std::size_t k = 0; k < out.mesh.faces.size(); ++k)
                {
                    const auto f = out.mesh.faces[k];
                    for (std::size_t c = 0; c < 3; ++c)
                    {
                        const auto a = f[c], b = f[(c + 1) % 3];
                        auto &s = sides[key(std::min(a, b), std::max(a, b))];
                        s.sense += a < b ? 1 : -1;
                        (s.uses == 0 ? s.z0 : s.z1) = zone_of[k];
                        ++s.uses;
                    }
                }
                std::map<std::pair<std::uint32_t, std::uint32_t>, std::size_t> borders;
                for (const auto &[k, s] : sides)
                {
                    r.open_sides += static_cast<std::size_t>(std::abs(s.sense));
                    if (s.uses > 2)
                        ++r.non_manifold;
                    else if (s.uses == 2 && s.z0 != s.z1)
                        ++borders[{std::min(s.z0, s.z1), std::max(s.z0, s.z1)}];
                }
                for (const auto &[ab, n] : borders)
                    r.borders.push_back({ab.first, ab.second, n});
            }
        };

        /// Zones: contiguous, in order, covering n faces; none: one.
        inline void check_zones(std::span<const StlZone> zones, std::size_t n)
        {
            std::size_t at = 0;
            for (std::size_t k = 0; k < zones.size(); ++k)
            {
                if (zones[k].first != at)
                    throw std::invalid_argument{std::format("STL: zone {} (\"{}\") starts at face {}, the faces before it end at {}", k, zones[k].name, zones[k].first, at)};
                at += zones[k].count;
            }
            if (!zones.empty() && at != n)
                throw std::invalid_argument{std::format("STL: the zones cover {} faces, the mesh has {}", at, n)};
        }

        /// The name of a solid: no line end; a zone, no blank at either end either (it is read
        /// back as the rest of its line, without them).
        inline void check_name(std::string_view name, std::string_view what, bool zone = true)
        {
            if (name.find_first_of("\r\n") != std::string_view::npos)
                throw std::invalid_argument{std::format("STL: {} \"{}\" has a line end", what, name)};
            if (zone && !name.empty() && (is_blank(name.front()) || is_blank(name.back())))
                throw std::invalid_argument{std::format("STL: {} \"{}\" starts or ends with a blank", what, name)};
        }

        /**
         * The STL bytes of n triangles (tri(k): their vertex indices) on the vertices V, in zones;
         * the triangles two corners of which are written at the same point dropped and counted.
         */
        template <typename T, typename Tri>
        auto write(std::span<const point<T, 3>> V, std::size_t n, Tri &&tri, std::span<const StlZone> zones, const StlWriteOptions &o) -> std::string
        {
            check_zones(zones, n);
            check_name(o.name, "solid name", false);
            if (o.attribute_zones && zones.size() > 65536)
                throw std::invalid_argument{std::format("STL: {} zones, more than the 65536 of a 16-bit attribute", zones.size())};
            if (!o.binary && !zones.empty())
                for (const auto &z : zones)
                {
                    check_name(z.name, "zone name");
                    if (z.name.empty() && o.name.empty())
                        throw std::invalid_argument{std::format("STL: a zone without a name (faces {} to {}) and no solid name to give it", z.first, z.first + z.count)};
                    if (z.name.empty()) // the zone takes the solid name: the rule of a zone name
                        check_name(o.name, "solid name given to a zone");
                }
            for (std::size_t i = 0; i < V.size(); ++i)
            {
                const bool finite = o.binary ? std::ranges::all_of(as_written<float>(V[i]), [](float x) { return std::isfinite(x); })
                                             : std::ranges::all_of(V[i], [](T x) { return std::isfinite(x); });
                if (!finite)
                    throw std::invalid_argument{std::format("STL: vertex {} is not finite{}", i, o.binary ? " in single precision" : "")};
            }
            // the triangles kept: no two corners written at the same point
            const auto same = [&](std::uint32_t a, std::uint32_t b) {
                if (a == b)
                    return true;
                if (o.binary)
                    return as_written<float>(V[a]) == as_written<float>(V[b]);
                return V[a] == V[b];
            };
            std::vector<char> keep(n, 1);
            std::size_t kept = n;
            for (std::size_t k = 0; k < n; ++k)
            {
                const std::array<std::uint32_t, 3> t = tri(k);
                if (same(t[0], t[1]) || same(t[1], t[2]) || same(t[2], t[0]))
                    keep[k] = 0, --kept;
            }
            if (o.dropped)
                *o.dropped = n - kept;
            if (o.merged)
            {
                // the distinct points (in T) of the triangles kept, then those of them written at
                // the point of another (binary: the same floats)
                std::size_t merged = 0;
                if (o.binary)
                {
                    std::unordered_map<std::array<T, 3>, char, KeyHash<T>, KeyEq<T>> seen;
                    std::unordered_map<std::array<float, 3>, char, KeyHash<float>, KeyEq<float>> written;
                    for (std::size_t k = 0; k < n; ++k)
                        if (keep[k])
                            for (const auto v : tri(k))
                                if (seen.try_emplace(as_written<T>(V[v]), 0).second && !written.try_emplace(as_written<float>(V[v]), 0).second)
                                    ++merged;
                }
                *o.merged = merged;
            }
            const StlZone whole{std::string{o.name}, 0, static_cast<std::uint32_t>(n)};
            const auto zs = zones.empty() ? std::span<const StlZone>{&whole, 1} : zones;
            std::string out;
            if (o.binary)
            {
                if (kept > std::numeric_limits<std::uint32_t>::max())
                    throw std::invalid_argument{std::format("STL: {} triangles, more than the count of a binary file holds", kept)};
                out.reserve(84 + 50 * kept);
                std::string header = "binary STL ";
                header.append(o.name.substr(0, 80 - std::min<std::size_t>(80, header.size())));
                header.resize(80, ' ');
                out += header;
                put(out, static_cast<std::uint32_t>(kept));
                for (std::size_t z = 0; z < zs.size(); ++z)
                    for (std::size_t k = zs[z].first; k < std::size_t(zs[z].first) + zs[z].count; ++k)
                    {
                        if (!keep[k])
                            continue;
                        const std::array<std::uint32_t, 3> t = tri(k);
                        for (T x : facet_normal(V[t[0]], V[t[1]], V[t[2]]))
                            put(out, static_cast<float>(x));
                        for (auto v : t)
                            for (float x : as_written<float>(V[v]))
                                put(out, x);
                        put(out, static_cast<std::uint16_t>(o.attribute_zones ? z : 0));
                    }
                return out;
            }
            for (const auto &z : zs)
            {
                const std::string_view name = z.name.empty() ? o.name : std::string_view{z.name};
                out.append("solid ").append(name) += '\n'; // ("solid \n" without a name, as before)
                for (std::size_t k = z.first; k < std::size_t(z.first) + z.count; ++k)
                {
                    if (!keep[k])
                        continue;
                    const std::array<std::uint32_t, 3> t = tri(k);
                    line(out, "  facet normal", facet_normal(V[t[0]], V[t[1]], V[t[2]]));
                    out += "    outer loop\n";
                    for (auto v : t)
                        line(out, "      vertex", V[v]);
                    out += "    endloop\n  endfacet\n";
                }
                out.append("endsolid ").append(name) += '\n';
            }
            return out;
        }

        /// The bytes of s, those that are not printable UTF-8 escaped (`\xNN`), to quote in a message.
        inline auto shown(std::string_view s) -> std::string
        {
            std::string out;
            const auto byte = [&](std::size_t i) { return static_cast<unsigned char>(s[i]); };
            for (std::size_t i = 0; i < s.size();)
            {
                const auto c = byte(i);
                // the length of a valid UTF-8 sequence at i, 0 if none
                std::size_t n = c >= 0x20 && c < 0x7F ? 1 : c >= 0xC2 && c <= 0xDF ? 2 : c >= 0xE0 && c <= 0xEF ? 3 : c >= 0xF0 && c <= 0xF4 ? 4 : 0;
                if (n > 1)
                {
                    if (i + n > s.size())
                        n = 0;
                    else
                    {
                        const auto c1 = byte(i + 1);
                        const bool first_ok = c == 0xE0 ? c1 >= 0xA0 && c1 <= 0xBF : c == 0xED ? c1 >= 0x80 && c1 <= 0x9F
                                            : c == 0xF0   ? c1 >= 0x90 && c1 <= 0xBF
                                            : c == 0xF4   ? c1 >= 0x80 && c1 <= 0x8F
                                                          : c1 >= 0x80 && c1 <= 0xBF;
                        if (!first_ok)
                            n = 0;
                        for (std::size_t k = 2; k < n && n != 0; ++k)
                            if (byte(i + k) < 0x80 || byte(i + k) > 0xBF)
                                n = 0;
                    }
                }
                if (n == 0)
                {
                    out += std::format("\\x{:02X}", c);
                    ++i;
                }
                else
                {
                    out.append(s.substr(i, n));
                    i += n;
                }
            }
            return out;
        }

        /// Whether the bytes may be those of a text: no control byte but blanks.
        inline bool is_text(std::string_view s)
        {
            return std::ranges::none_of(s, [](char ch) {
                const auto c = static_cast<unsigned char>(ch);
                return (c < 0x20 && !is_blank(ch)) || c == 0x7F;
            });
        }

        /// The words of an ASCII STL, with their line.
        class Words
        {
            std::string_view s_;
            std::size_t pos_{}, line_{1};

        public:
            explicit Words(std::string_view s) : s_{s} {}
            std::size_t line() const { return line_; }
            /// Skips blanks, counting the lines (`\n`, `\r\n`, a lone `\r`).
            void blanks()
            {
                while (pos_ < s_.size() && is_blank(s_[pos_]))
                {
                    if (s_[pos_] == '\n' || (s_[pos_] == '\r' && (pos_ + 1 == s_.size() || s_[pos_ + 1] != '\n')))
                        ++line_;
                    ++pos_;
                }
            }
            auto next() -> std::string_view
            {
                blanks();
                const auto start = pos_;
                while (pos_ < s_.size() && !is_blank(s_[pos_]))
                    ++pos_;
                return s_.substr(start, pos_ - start);
            }
            /// The rest of the current line, without its blanks at either end.
            auto rest_of_line() -> std::string_view
            {
                const auto end = std::min(s_.find_first_of("\r\n", pos_), s_.size());
                auto r = s_.substr(pos_, end - pos_);
                pos_ = end;
                while (!r.empty() && is_blank(r.front()))
                    r.remove_prefix(1);
                while (!r.empty() && is_blank(r.back()))
                    r.remove_suffix(1);
                return r;
            }
        };

        inline bool keyword(std::string_view w, std::string_view k)
        {
            return w.size() == k.size() && std::ranges::equal(w, k, [](char a, char b) { return (a >= 'A' && a <= 'Z' ? char(a - 'A' + 'a') : a) == b; });
        }

        /// The solids of an ASCII STL into the welder.
        template <obj_real T>
        void ascii(Words &words, Welder<T> &w, std::string_view source)
        {
            const auto many = [&](std::size_t line) { return StlError{source, line, 0, std::format("more than {} vertices", obj_detail::max_vertices)}; };
            const auto real = [&](std::string_view s) {
                T x{};
                if (s.empty())
                    throw StlError{source, words.line(), 0, "a number is missing"};
                if (parse_real(s, x) != std::errc{} || !std::isfinite(x))
                    throw StlError{source, words.line(), 0, std::format("\"{}\" is not a finite number{}", shown(s), std::same_as<T, float> ? " (as a float)" : "")};
                return x;
            };
            const auto expect = [&](std::string_view k, std::string_view after) {
                const auto x = words.next();
                if (!keyword(x, k))
                    throw StlError{source, words.line(), 0, x.empty() ? std::format("the file ends where \"{}\" is expected {}", k, after) : std::format("\"{}\" where \"{}\" is expected {}", shown(x), k, after)};
            };
            for (auto x = words.next(); !x.empty(); x = words.next())
            {
                if (!keyword(x, "solid"))
                    throw StlError{source, words.line(), 0, std::format("\"{}\" where \"solid\" (or the end of the file) is expected", shown(x))};
                const auto z = static_cast<std::uint32_t>(w.out.zones.size());
                w.out.zones.push_back({std::string{words.rest_of_line()}, static_cast<std::uint32_t>(w.out.mesh.faces.size()), 0});
                for (;;)
                {
                    const auto k = words.next();
                    if (k.empty())
                        throw StlError{source, words.line(), 0, std::format("the file ends inside solid \"{}\"", shown(w.out.zones.back().name))};
                    if (keyword(k, "endsolid"))
                    {
                        (void)words.rest_of_line();
                        break;
                    }
                    if (!keyword(k, "facet"))
                        throw StlError{source, words.line(), 0, std::format("\"{}\" where \"facet\" or \"endsolid\" is expected", shown(k))};
                    const auto facet_line = words.line();
                    expect("normal", "after \"facet\"");
                    std::array<T, 3> normal{};
                    for (auto &v : normal)
                        v = real(words.next());
                    expect("outer", "after the normal");
                    expect("loop", "after \"outer\"");
                    std::array<std::array<T, 3>, 3> c{};
                    std::size_t n = 0;
                    std::string_view v;
                    while (keyword(v = words.next(), "vertex"))
                    {
                        std::array<T, 3> p{};
                        for (auto &q : p)
                            q = real(words.next());
                        if (n < 3)
                            c[n] = p;
                        ++n;
                    }
                    if (!keyword(v, "endloop"))
                        throw StlError{source, words.line(), 0, v.empty() ? std::string{"the file ends inside a facet"} : std::format("\"{}\" where \"vertex\" or \"endloop\" is expected", shown(v))};
                    if (n != 3)
                        throw StlError{source, facet_line, 0, std::format("a facet has {} vertices, not 3", n)};
                    expect("endfacet", "after \"endloop\"");
                    const auto kept = w.out.mesh.faces.size();
                    if (!w.facet(c, normal, z))
                        throw many(facet_line);
                    w.out.zones.back().count += static_cast<std::uint32_t>(w.out.mesh.faces.size() - kept);
                }
            }
        }

        /// What the size of a binary file asks for, against what it is.
        inline auto binary_size(std::string_view bytes) -> std::string
        {
            if (bytes.size() < 84)
                return std::format("{} bytes, fewer than the 84 of a binary header", bytes.size());
            const auto n = get_u32(bytes, 80);
            return std::format("{} bytes, where the count of {} triangle{} at byte 80 asks for {}", bytes.size(), n, n == 1 ? "" : "s",
                               std::uint64_t{n} * 50 + 84);
        }
    }

    /**
     * @brief The mesh of an STL file in memory, its zones and its report (see the file comment).
     *
     * @param source what the bytes are, for the message of an error (a file name)
     * @throws StlError naming the line (ASCII) or the byte (binary) of the first fault
     */
    template <obj_real T = double>
    [[nodiscard]] auto read_stl(std::string_view bytes, const StlReadOptions &o = {}, std::string_view source = "STL") -> StlRead<T>
    {
        using namespace stl_detail;
        Welder<T> w;
        auto &r = w.out.report;
        const auto many = [&](std::size_t line, std::size_t offset) {
            return StlError{source, line, offset, std::format("more than {} vertices", obj_detail::max_vertices)};
        };
        const bool binary = bytes.size() >= 84 && std::uint64_t{get_u32(bytes, 80)} * 50 + 84 == bytes.size();
        if (binary)
        {
            r.binary = true;
            const std::size_t n = get_u32(bytes, 80);
            std::vector<std::uint16_t> attribute;
            attribute.reserve(n);
            std::size_t values = 0; // the largest attribute of the file, plus one
            for (std::size_t k = 0; k < n; ++k)
            {
                const std::size_t at = 84 + 50 * k;
                std::array<T, 3> normal{};
                std::array<std::array<T, 3>, 3> c{};
                for (std::size_t i = 0; i < 12; ++i)
                {
                    const float x = get_f32(bytes, at + 4 * i);
                    if (!std::isfinite(x))
                        throw StlError{source, 0, at + 4 * i, std::format("facet {}: a number that is not finite", k + 1)};
                    (i < 3 ? normal[i] : c[(i - 3) / 3][(i - 3) % 3]) = static_cast<T>(x);
                }
                const auto a = static_cast<std::uint16_t>(static_cast<unsigned char>(bytes[at + 48]) | (static_cast<unsigned char>(bytes[at + 49]) << 8));
                r.attributes += a != 0;
                values = std::max<std::size_t>(values, std::size_t{a} + 1);
                const auto kept = w.out.mesh.faces.size();
                if (!w.facet(c, normal, o.attribute_zones ? a : 0))
                    throw many(0, at);
                if (w.out.mesh.faces.size() != kept)
                    attribute.push_back(a);
            }
            if (!o.attribute_zones)
                w.out.zones.push_back({{}, 0, static_cast<std::uint32_t>(w.out.mesh.faces.size())});
            else
            {
                // a zone per value of the attribute, from 0 to the largest (empty for a value no
                // triangle kept has, so that the index of a zone is its value), its triangles in
                // the order of the file
                const auto &F = w.out.mesh.faces;
                for (std::size_t z = 0; z < values; ++z)
                    w.out.zones.push_back({std::format("zone{}", z), 0, 0});
                for (const auto a : attribute)
                    ++w.out.zones[a].count;
                std::vector<std::uint32_t> at(values);
                for (std::size_t z = 1; z < values; ++z)
                    w.out.zones[z].first = at[z] = w.out.zones[z - 1].first + w.out.zones[z - 1].count;
                std::vector<std::uint32_t> order(F.size());
                for (std::uint32_t k = 0; k < order.size(); ++k)
                    order[at[attribute[k]]++] = k;
                Polygons faces;
                for (const auto k : order)
                    faces.push_back(F[k]);
                if (w.out.zones.empty())
                    w.out.zones.push_back({{}, 0, 0});
                // the zones by index from here on (the borders)
                w.zone_of.clear();
                for (std::uint32_t z = 0; z < w.out.zones.size(); ++z)
                    w.zone_of.insert(w.zone_of.end(), w.out.zones[z].count, z);
                w.out.mesh.faces = std::move(faces);
            }
            w.report();
            return std::move(w.out);
        }
        auto text = bytes;
        if (text.starts_with("\xEF\xBB\xBF"))
            text.remove_prefix(3);
        Words words{text};
        {
            Words probe{text};
            if (!keyword(probe.next(), "solid"))
            {
                if (bytes.empty())
                    throw StlError{source, 0, 0, "an empty file"};
                throw StlError{source, 0, 0, std::format("neither ASCII (no \"solid\" first) nor binary: {}", binary_size(bytes))};
            }
        }
        try
        {
            ascii(words, w, source);
        }
        catch (const StlError &)
        {
            // a binary file of a wrong size whose header starts with "solid": say so
            if (!is_text(text.substr(0, 84))) // (the header and the count of a binary file)
                throw StlError{source, 0, 0, std::format("not ASCII (bytes no text holds) and not binary: {}", binary_size(bytes))};
            throw;
        }
        w.report();
        return std::move(w.out);
    }

    /**
     * @brief The mesh of an STL file (`read_stl`).
     *
     * @throws std::filesystem::filesystem_error if the file cannot be read, StlError on a fault
     */
    template <obj_real T = double>
    [[nodiscard]] auto read_stl_file(const std::filesystem::path &path, const StlReadOptions &o = {}) -> StlRead<T>
    {
        return read_stl<T>(read_text_or_throw(path, "cannot read the STL file"), o, utf8_string(path));
    }

    /**
     * @brief The STL bytes of a triangle mesh in zones (see the file comment).
     *
     * @throws std::invalid_argument for a face of other than 3 vertices, a reference out of
     * range, a vertex not finite (in single precision for the binary form), lines or points,
     * zones not contiguous or not covering the faces, a zone without a name and no name in the
     * options (ASCII), a name with a line end or a blank at either end, more than 65536 zones in
     * the attribute
     */
    template <obj_real T>
    [[nodiscard]] auto write_stl(const PolygonMesh<T> &mesh, std::span<const StlZone> zones = {}, const StlWriteOptions &o = {}) -> std::string
    {
        const auto n = mesh.vertices.size();
        if (!mesh.lines.empty() || !mesh.points.empty())
            throw std::invalid_argument{"STL: the mesh has lines or points, which STL does not hold"};
        for (std::size_t k = 0; k < mesh.faces.size(); ++k)
        {
            const auto f = mesh.faces[k];
            if (f.size() != 3)
                throw std::invalid_argument{std::format("STL: face {} has {} vertices, not 3", k, f.size())};
            for (const auto v : f)
                if (v >= n)
                    throw std::invalid_argument{std::format("STL: face {} refers to vertex {}, the mesh has {}", k, v, n)};
        }
        return stl_detail::write(std::span<const point<T, 3>>{mesh.vertices}, mesh.faces.size(),
                                 [&](std::size_t k) {
                                     const auto f = mesh.faces[k];
                                     return std::array<std::uint32_t, 3>{f[0], f[1], f[2]};
                                 },
                                 zones, o);
    }

    /**
     * @brief Writes the STL file of a triangle mesh in zones (`write_stl`), whole or not at all.
     *
     * Without a name in the options, that of the file (its stem).
     *
     * @throws std::invalid_argument as write_stl, std::filesystem::filesystem_error if the file
     * cannot be written
     */
    template <obj_real T>
    void write_stl_file(const PolygonMesh<T> &mesh, const std::filesystem::path &path, std::span<const StlZone> zones = {}, StlWriteOptions o = {})
    {
        const auto stem = utf8_string(path.stem());
        if (o.name.empty())
            o.name = stem;
        write_text_atomic(path, write_stl(mesh, zones, o));
    }
}
