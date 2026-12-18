# Fichiers STL : lecture, écriture, zones

| | |
|---|---|
| PR | branche `feat/io-stl` |
| Fichiers | `gbs-io/stl.h` (nouveau), `gbs-io/mesh_writer.h`, `gbs-io/files.h` (écriture atomique d'octets, si besoin), `python/gbsBindBrepOps.cpp`, `tests/tests_io_stl.cpp` (nouveau), `tests/tests_brep_mesh.cpp`, `python/tests/test_brep_mesh.py`, guide (`docs/sources/brep/guide/10_meshing.md`, `11_data_exchange.md`, `limits.md`, `docs/sources/geometry/guide/14_files.md`), `News.md` |
| Statut | Implémenté ; points 3 et 4 du § 9 à valider, écarts au § 10 |

## 1. Objectif

gbs n'écrit du STL que depuis un maillage du BREP (`write_stl` de
`mesh_writer.h`), en un seul solide, et n'en lit pas. Cette PR apporte :

- la **lecture** des deux formes (binaire, ASCII), avec soudure des sommets ;
- l'**écriture** d'un maillage de triangles quelconque (`PolygonMesh`), en plus
  de celle d'un `brep::Mesh` ;
- les **zones** : des groupes de triangles nommés (entrée, sortie, paroi…),
  tirés des noms des faces du modèle à l'écriture, rendus à la lecture ;
- la garantie que les faces et les zones **coïncident aux nœuds de leurs
  arêtes communes** : mêmes nœuds, au bit près, dans le fichier, et un maillage
  relu fermé quand le maillage écrit l'était. En binaire, cette fidélité suppose
  que les sommets restent distincts en `float` ; sinon les sommets confondus
  sont comptés à l'écriture (§ 5).

## 2. Scénario d'usage

Ce que l'utilisateur veut écrire (Python ; les noms suivent l'API existante,
à ajuster à la marge) :

```python
m = brep.Model()
duct = ...                                  # un solide : une veine
m.set_name(inlet_face, "inlet")
m.set_name(outlet_face, "outlet")           # les autres faces sans nom
mesh = brep.mesh(m, duct)

zoned = brep.stl_zones(m, mesh, default="wall")
brep.write_stl(zoned.mesh, "duct.stl", zones=zoned.zones, binary=False)

back = brep.read_stl("duct.stl")
assert sorted(z.name for z in back.zones) == ["inlet", "outlet", "wall"]
# (dans l'ordre de la première face de chaque zone dans le maillage : wall peut venir d'abord)
assert back.report.open_sides == 0          # fermé : les zones se raccordent nœud à nœud
assert back.report.degenerate == 0
```

Il devient test d'acceptation (C++ et Python) et exemple du guide.

## 3. API

```cpp
namespace gbs::io // gbs-io/stl.h, sans dépendance au BREP
{
    /// Une zone : les triangles faces[first, first + count) du maillage.
    struct StlZone { std::string name; std::uint32_t first{}, count{}; auto operator==(const StlZone &) const -> bool = default; };

    /// Un maillage de triangles et ses zones (contiguës, dans l'ordre, couvrant toutes les faces ; aucune : une seule zone sans nom).
    template <obj_real T> struct StlMesh { PolygonMesh<T> mesh; std::vector<StlZone> zones; };

    struct StlBorder { std::uint32_t a, b; std::size_t sides; }; ///< côtés communs aux zones a < b

    struct StlReport
    {
        bool binary{};
        std::size_t facets{};        ///< triangles du fichier
        std::size_t degenerate{};    ///< retirés : deux coins au même point
        std::size_t open_sides{};    ///< comme brep::open_sides, sur le maillage soudé
        std::size_t non_manifold{};  ///< côtés portés par plus de deux triangles
        std::size_t flipped{};       ///< normale du fichier opposée au sens des coins (non nulle)
        std::size_t attributes{};    ///< triangles d'attribut non nul (binaire)
        std::vector<StlBorder> borders;
    };
    template <obj_real T> struct StlRead : StlMesh<T> { StlReport report; };

    struct StlReadOptions  { bool attribute_zones{false}; };
    struct StlWriteOptions { bool binary{true}; bool attribute_zones{false}; std::string_view name{}; std::size_t *dropped{}, *merged{}; };

    class StlError : public TextError { std::size_t line; std::size_t offset; }; // ligne (ASCII) ou octet (binaire)

    template <obj_real T = double> auto read_stl(std::string_view bytes, const StlReadOptions & = {}, std::string_view source = "STL") -> StlRead<T>;
    template <obj_real T = double> auto read_stl_file(const std::filesystem::path &, const StlReadOptions & = {}) -> StlRead<T>;

    template <obj_real T> auto write_stl(const PolygonMesh<T> &, std::span<const StlZone> zones = {}, const StlWriteOptions & = {}) -> std::string;
    template <obj_real T> void write_stl_file(const PolygonMesh<T> &, const std::filesystem::path &, std::span<const StlZone> zones = {}, const StlWriteOptions & = {});
}
namespace gbs::io // gbs-io/mesh_writer.h, avec le BREP
{
    /// Les triangles de mesh rangés par zone : les faces de même nom ensemble, celles sans nom dans default_name.
    template <std::floating_point T> auto stl_zones(const brep::Model<T> &, const brep::Mesh<T> &, std::string_view default_name) -> StlMesh<T>;
}
```

- `write_stl(const brep::Mesh<T> &, bool, std::string_view)` et
  `write_stl_file(const brep::Mesh<T> &, path, bool)` **gardent leur signature
  et leur sortie** (un solide, mêmes octets), sauf le retrait des triangles
  dégénérés (§ 5), et passent par le même écrivain.
- Les fonctions nouvelles lèvent (`StlError`, `std::invalid_argument`,
  `filesystem_error`), comme `obj.h` ; celles du BREP existantes gardent leur
  `BuildResult`.
- Python (`gbs.brep`) : `read_stl(path, attribute_zones=False)` et
  `read_stl_bytes(data, …)` → `StlRead` à `mesh` (`PolygonMesh`), `zones` (liste de
  `StlZone`, à `name`, `first`, `count`, qui se déplie en tuple), `report` ;
  `write_stl(polygon_mesh, path, zones=[], binary=True, attribute_zones=False,
  name="")` en surcharge de l'existante, qui rend `(dropped, merged)` : les
  triangles retirés et les sommets confondus (§ 5) ;
  `write_stl_bytes(…)` ; `stl_zones(model, mesh, default="")` → `StlMesh` ;
  une zone se donne aussi en tuple `(name, first, count)` ; `StlError` sous-classe de
  `ValueError` (`line`, `offset`, `reason`). Sans le GIL.

## 4. Zones

- **D'où elles viennent** : `stl_zones` groupe les faces du modèle par nom
  (`Model::name(FaceId)`), dans l'ordre de première apparition dans
  `Mesh::faces` ; les faces sans nom vont dans la zone `default_name` (vide :
  le nom du fichier à l'écriture). Les triangles sont permutés pour que chaque
  zone soit contiguë ; les **sommets ne changent pas** (mêmes indices, mêmes
  coordonnées), donc les nœuds communs à deux zones restent communs.
- **ASCII** : un bloc `solid <nom>` … `endsolid <nom>` par zone, à la suite
  dans un seul fichier (convention des outils de CFD). Une zone sans nom prend
  celui des options (`name`, le nom du fichier par `write_stl_file`) ; vide lui
  aussi, refus. Un nom portant un saut de ligne, ou un blanc à l'un de ses bouts,
  est refusé ; les espaces intérieurs sont gardés (le nom est le reste de la
  ligne, relu sans ses blancs de bout).
- **Binaire** : le format n'a pas de zones. Sans option, un seul solide :
  les zones et leurs noms sont perdus, et la documentation le dit. Avec
  `attribute_zones`,
  l'attribut de 16 bits de chaque triangle porte l'indice de sa zone (depuis
  0 ; plus de 65 536 zones : refus) ; les noms ne sont pas écrits.
- **Lecture** : en ASCII, une zone par bloc `solid`, dans l'ordre du fichier
  (deux blocs de même nom restent deux zones). En binaire, une zone sans nom ;
  avec `attribute_zones`, une zone `zone<k>` par valeur k de 0 à la plus grande
  valeur du fichier, vide pour une valeur qu'aucun triangle gardé ne porte :
  l'indice d'une zone, dans `borders` aussi, est sa valeur d'attribut ; les
  triangles regroupés de façon stable. L'option n'est pas faite pour les
  fichiers dont l'attribut porte une couleur (bit 15 levé) : un seul triangle
  coloré donne des dizaines de milliers de zones vides. Sans l'option, les
  attributs non nuls sont comptés (`StlReport::attributes`), pas interprétés.
- **Noms non UTF-8** : le nom d'un `solid` lu est gardé octet pour octet en
  C++ (un fichier en Latin-1, par exemple). En Python, `StlZone.name` le décode
  en UTF-8, chaque octet invalide remplacé par U+FFFD, sans jamais lever.
- **Nom des options pris par une zone** (ASCII) : la règle des noms de zones
  s'applique (pas de blanc de bout). Sans zones, le nom du solide garde la
  règle d'avant (pas de saut de ligne seulement), comme pour un `brep::Mesh`.

## 5. Coïncidence aux arêtes

**À l'écriture.** `brep::mesh` discrétise chaque arête une fois et les faces
qui la partagent ont les mêmes indices de sommets. Chaque coordonnée écrite ne
dépend que du sommet : le même `float` en binaire, la même décimale en ASCII
(`append_real`, forme la plus courte qui se relit exactement). Deux faces,
deux zones, écrivent donc leurs nœuds communs **identiques au bit près**.

**L'arrondi en simple précision.** En binaire, deux sommets distincts en
`double` peuvent s'arrondir au même `float`. Le triangle qui a deux coins au
même point écrit est **retiré** : son voisin de l'autre côté du côté écrasé
l'est aussi (il a les deux mêmes coins), et les deux côtés restants de chacun
se referment l'un sur l'autre : chaque côté d'un maillage fermé reste porté une
fois dans chaque sens (`open_sides` nul à la relecture). La comparaison
se fait sur les coordonnées **telles qu'écrites**.

**Ce que le binaire ne garantit pas.** Deux sommets qui ne partagent aucun
triangle peuvent aussi s'arrondir au même `float` : les deux flancs d'une pièce
mince, ou les points symétriques d'une petite sphère, loin de l'origine. Ils ne
font plus qu'un nœud à la relecture : le maillage relu a des côtés de plus de
deux triangles (`non_manifold`) et ses `borders` changent, même si `open_sides`
reste nul. Le binaire n'est donc fidèle que si les sommets restent distincts en
`float`. Ce cas n'est pas refusé : les sommets des triangles écrits dont le
point écrit est déjà celui d'un autre sommet, distinct en T, sont comptés
(`StlWriteOptions::merged`, table de hachage, coût linéaire). Un sommet
présent deux fois dans le maillage au même point en T n'est pas compté (il
n'est qu'un nœud déjà). L'ASCII écrit la décimale exacte et ne confond rien. La normale du triangle est
calculée sur ses coins en T, comme avant (nulle s'ils sont alignés : `0 0 0`),
pour que l'écriture d'un `brep::Mesh` garde ses octets. Le nombre de triangles
retirés est rendu par `StlWriteOptions::dropped`, s'il est donné.

**À la lecture.** Les sommets sont soudés par **égalité exacte** des trois
coordonnées (−0 et 0 égaux), par table de hachage : jamais deux nœuds
distincts fusionnés, coût linéaire. Un triangle à deux coins soudés est retiré
et compté. Une coordonnée non finie est refusée. La soudure à une tolérance
n'est pas dans cette PR (§ 9, point 3).

**Le diagnostic** (`StlReport`), calculé sur le maillage soudé : côtés ouverts
(même compte orienté que `brep::open_sides`), côtés portés par plus de deux
triangles, et pour chaque paire de zones voisines le nombre de côtés communs
(`borders`, sur les côtés de deux triangles exactement, quel que soit leur
sens : deux triangles de même sens, d'orientation discordante, font un côté
commun aussi, compté par ailleurs dans `open_sides`). Un côté de la frontière
d'une zone qui n'a pas son vis-à-vis dans une autre est un côté ouvert du tout :
c'est là que se voit un défaut de raccord entre zones.

## 6. Lecture : forme et fautes

- **Forme** : binaire si la taille vaut `84 + 50 n`, n lu aux octets 80 à 83
  (un binaire peut commencer par `solid`) ; sinon ASCII si le premier mot est
  `solid` ; sinon `StlError`. Un binaire tronqué ou trop long tombe dans le
  second cas et est refusé avec la taille attendue. S'il commence par `solid`
  (fréquent), la lecture ASCII échoue ; si le fichier porte alors des octets
  qu'un texte n'a pas (octet de contrôle autre qu'un blanc) dans ses 84
  premiers octets (l'en-tête et le compte d'un binaire ; le compte de moins de
  2²⁴ triangles a un octet nul), le refus est celui d'un binaire de mauvaise
  taille, avec la taille attendue. Un fichier ASCII fautif portant un octet de
  contrôle plus loin (0x1A de fin de fichier DOS) garde son refus à la ligne. Aucun octet de
  fin n'est toléré. Dans tout message, les octets d'un mot cité qui ne sont pas
  de l'UTF-8 imprimable sont échappés (`\xNN`).
- **ASCII** : mots-clés sans égard à la casse, blancs et fins de ligne
  (`\n`, `\r\n`, `\r`) libres, marque d'ordre des octets sautée ; `facet
  normal x y z`, `outer loop`, trois `vertex x y z`, `endloop`, `endfacet` ;
  `endsolid` avec ou sans nom. Réels par `parse_real`, lus en T en un seul
  arrondi. Refusés avec la ligne : un mot inattendu, un nombre de sommets
  autre que 3 (la ligne du `facet`), un réel absent, mal formé ou non fini, une
  fin de fichier dans un solide (la ligne qui suit le dernier saut de ligne).
- **Binaire** : petit-boutiste quel que soit l'hôte ; l'en-tête n'est pas
  interprété. Plus de 2³² − 1 sommets après soudure : refus.
- La normale du fichier n'est pas gardée (elle se recalcule) ; l'orientation
  est celle de l'ordre des coins. Les normales contraires sont comptées
  (`flipped`).

## 7. Écriture d'un `PolygonMesh`

L'en-tête binaire est `binary STL <nom>`, comme celui du `brep::Mesh`.
Toutes les faces doivent être des triangles : une face d'un autre nombre de
côtés, une référence hors des sommets, un sommet non fini (ou non fini en
`float` pour le binaire), des zones non contiguës ou ne couvrant pas les faces
lèvent `std::invalid_argument` avant d'écrire. Les lignes et les points du
maillage ne sont pas écrits (le STL n'en a pas) : refus s'il y en a. Le
fichier s'écrit entier ou pas du tout (comme `write_text_atomic`, en octets) ;
les deux fonctions du BREP existantes en profitent aussi, ce qui lève la limite
notée dans `limits.md` pour le STL.

## 8. Validation

`tests/tests_io_stl.cpp` :

| Test | Contenu |
|---|---|
| `zones_meet_node_to_node` | le scénario du § 2 sur un solide à faces courbes (cylindre ou veine), 3 zones : écrit en ASCII, en binaire avec attributs ; relu : zones, noms (ASCII), `open_sides == 0`, `non_manifold == 0`, `borders` égal à celui du maillage d'origine, mêmes nœuds le long de chaque arête commune à deux zones (ensembles de points égaux bit à bit) |
| `round_trip_exact` | `PolygonMesh<float>` au hasard : binaire et ASCII relus égaux bit pour bit ; `double` en ASCII aussi ; réécriture identique |
| `single_precision_collapse` | deux sommets à un demi-ulp `float` l'un de l'autre sur une arête commune : les deux triangles écrasés retirés, le reste fermé, le compte rendu ; une petite sphère loin de l'origine : `merged` non nul, `non_manifold` non nul à la relecture, `open_sides` nul |
| `attribute_zones_by_value` | une zone vide entre deux : relue vide à son indice, `borders` par valeur d'attribut |
| `detects_the_form` | binaire commençant par `solid`, ASCII, binaire tronqué, fichier vide, texte quelconque ; binaire commençant par `solid` d'un octet de moins ou de plus : refus binaire avec la taille attendue ; octets échappés |
| `ascii_as_others_write_it` | casse mêlée, `\r\n`, indentation par tabulations, `endsolid` sans nom, nom avec espaces, plusieurs solides, normales nulles ou contraires (`flipped`) |
| `faults_named` | chaque refus du § 6 et du § 7, sa ligne ou son octet |
| `open_and_non_manifold` | une face ôtée : ses côtés ouverts comptés ; un triangle en trop sur un côté : `non_manifold` |
| `whatever_the_locale` | comme pour l'OBJ |
| `files` | aller-retour par fichier, fichier absent, écriture atomique |

`tests/tests_brep_mesh.cpp` : les tests STL existants passent sans changement ;
`stl_zones` sur un résultat de booléen (faces nommées, non contiguës dans le
maillage) ; `stl_and_obj_files_whole` (STL et OBJ d'un `brep::Mesh` écrits
entiers par-dessus un ancien fichier, aucun fichier temporaire laissé, ASCII
sans nom aux octets d'avant, nom à saut de ligne refusé). `python/tests/test_brep_mesh.py` : le scénario du § 2.

Note d'illustration (hors dépôt) : une pièce relue, colorée par zone ; un zoom
sur une arête entre deux zones, les nœuds des deux côtés.

## 9. À valider

1. **Zones en binaire par l'attribut de 16 bits**, sur option, noms perdus
   (recommandé) ; l'ASCII reste la forme des zones nommées. Sinon : un fichier
   par zone.
2. **Faces sans nom dans une seule zone par défaut** (recommandé) ; sinon une
   zone par face.
3. **Soudure exacte seulement dans cette PR** (recommandé) : elle suffit aux
   fichiers écrits proprement et ne fusionne jamais deux nœuds distincts ; les
   fichiers mal raccordés se voient dans le diagnostic. Une soudure à une
   tolérance viendrait dans une PR à part, si un fichier réel la demande.
4. **Triangles dégénérés retirés à l'écriture du `brep::Mesh`** aussi : la
   taille d'un binaire n'est plus toujours `84 + 50 ×` le nombre de triangles
   du maillage quand deux sommets s'écrasent en `float` (recommandé : un
   fichier sans triangle d'aire nulle).

## 10. Écarts de l'implémentation à la note

- `StlWriteOptions::dropped` : la forme du compte des triangles retirés à
  l'écriture (§ 5), laissée à l'implémentation.
- La normale d'une facette est calculée sur ses coins en T, et non sur les
  coordonnées écrites (§ 5) : ainsi l'écriture d'un `brep::Mesh` donne les mêmes
  octets qu'avant (vérifié sur un cylindre, une sphère et un coude, binaire et
  ASCII). En simple précision, l'écart est d'un arrondi `float`.
- Noms des zones (§ 4) : une zone sans nom prend le nom des options (celui du
  fichier par `write_stl_file`), ce qui donne son sens à `default_name` vide ;
  un nom à blanc de bout est refusé, puisque la lecture le rend sans eux.
- Lecture binaire avec `attribute_zones` (§ 4) : une zone par valeur, de 0 à
  la plus grande, vides comprises, pour que l'indice d'une zone soit sa valeur.
- `borders` (§ 5) : sur les côtés de deux triangles exactement ; un côté non
  manifold est compté dans `non_manifold` seulement.
- Python (§ 3) : une classe `StlZone` (itérable en `(name, first, count)`),
  `write_stl` rend `(dropped, merged)` et prend `name`, et `write_stl_bytes` en
  plus.
- `write_stl` d'un `brep::Mesh` lève `std::invalid_argument` pour un sommet non
  fini (en `float` pour le binaire) ou un nom à saut de ligne (§ 7) ;
  `write_stl_file` en fait un `InvalidFile`. Sans nom, l'ASCII garde ses octets
  d'avant (`solid \n`, `endsolid \n`).
- `StlWriteOptions::merged` (§ 5) : les sommets confondus en `float` comptés,
  sans refus.
- `write_obj_file` d'un `brep::Mesh` écrit aussi son fichier entier ou pas du
  tout.
- Python : `write_stl` d'un `brep.Mesh` rend aussi `(dropped, merged)`, par une
  variante interne (`mesh_writer_detail::write_stl_file`) ; la fonction C++
  publique garde sa signature. `StlError` a une docstring (`line`, `offset`,
  `reason` ; `line` et `offset` à 0 quand la faute n'est pas localisée).
