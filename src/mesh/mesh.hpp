#pragma once
#include <vector>
#include <string>
#include <array>


namespace continua {

/// A named group of boundary faces. It exists so that a boundary condition can
/// be attached to one part of the domain boundary, for example "left" or
/// "inlet".
///
/// The group is the run of consecutive face indices `begin`, `begin + 1`, ...,
/// `end - 1`. `begin` is included and `end` is not, so the group holds
/// `end - begin` faces.
struct BoundaryRegion {
  std::string name;  ///< label used to find the region, such as "left"
  int begin = 0;     ///< index of the region's first face
  int end = 0;       ///< one past the index of the region's last face
};

/// A finite volume mesh, stored as what a face-based solver needs: for every
/// face, the two cells it separates and its geometry.
///
/// A Mesh is plain data. A builder such as make_line_mesh() fills it once.
/// After that it is passed around as `const Mesh&` and is not changed.
///
/// Layout. Each quantity is its own array. Arrays named `cell_*` have
/// `n_cells` entries and are indexed by cell number. Arrays named `face_*`
/// have `n_faces` entries and are indexed by face number.
///
/// Face order. Interior faces, which separate two cells, come first and have
/// the numbers 0 to `n_interior_faces - 1`. Boundary faces, which touch one
/// cell, come after them and have the numbers `n_interior_faces` to
/// `n_faces - 1`. Every boundary face belongs to exactly one entry of
/// `boundary_regions`.
///
/// Orientation. Every face has an owner cell, and the face normal points out
/// of that cell. On an interior face the normal therefore points from the
/// owner into the neighbor, so a flux along the normal leaves the owner and
/// enters the neighbor. On a boundary face the normal points out of the
/// domain.
///
/// Vectors. Points and directions always have three components, whatever
/// `dim` is. Components past `dim` are zero, so in 1D only the first one, x,
/// is used.
struct Mesh {
    int dim = 0;               ///< number of space dimensions: 1, 2 or 3
    int n_cells = 0;           ///< number of cells
    int n_faces = 0;           ///< number of faces, interior and boundary together
    int n_interior_faces = 0;  ///< number of interior faces, which are numbered first

    /// Size of each cell: its length in 1D, area in 2D, volume in 3D. Always
    /// positive.
    std::vector<double> cell_volume;
    /// Center of each cell.
    std::vector<std::array<double, 3>> cell_centroid;

    /// The cell that each face's normal points out of. Every face has one.
    std::vector<int> face_owner;
    /// The cell on the other side of each interior face. A boundary face has
    /// no such cell, and its entry is -1.
    std::vector<int> face_neighbor;
    /// Unit normal of each face, pointing out of the face's owner.
    std::vector<std::array<double, 3>> face_normal;
    /// Size of each face: 1 in 1D, where a face is a point, length in 2D and
    /// area in 3D.
    std::vector<double> face_area;
    /// Center of each face.
    std::vector<std::array<double, 3>> face_centroid;
    /// The step across each face, used for differences such as a gradient
    /// normal to the face. On an interior face it runs from the owner's
    /// centroid to the neighbor's centroid. On a boundary face it runs from
    /// the owner's centroid to the face centroid. Where a periodic mesh wraps
    /// around, it is the short step through the face, which is not the
    /// difference of the two entries of `cell_centroid`.
    std::vector<std::array<double, 3>> face_delta;

    /// The named parts of the boundary. Together they contain every boundary
    /// face exactly once. Empty when the mesh has no boundary faces.
    std::vector<BoundaryRegion> boundary_regions;
};

/// Builds a 1D mesh on a line from the positions of its nodes.
///
/// `nodes` holds the x coordinates of the points that separate the cells,
/// from left to right. N + 1 nodes give N cells, and cell `c` lies between
/// `nodes[c]` and `nodes[c + 1]`. Unevenly spaced nodes give a stretched mesh.
///
/// Numbering for N cells when `periodic` is false:
///
///     face: N-1     0      1      2    N-2       N
///     cell:  |--c0--|--c1--|--c2--| ... |--cN-1--|
///     node:  0      1      2      3    N-1       N
///
/// Interior face `f` is at `nodes[f + 1]`, with owner `f` and neighbor
/// `f + 1`. The two ends are boundary faces: face N-1 at `nodes[0]`, in the
/// region "left", and face N at `nodes[N]`, in the region "right".
///
/// When `periodic` is true the right end is joined to the left end. There are
/// then N faces, all interior, and no boundary regions. Face N-1 is the joined
/// one, with owner N-1 and neighbor 0.
///
/// Throws std::runtime_error if `nodes` has fewer than two entries or is not
/// strictly increasing.
Mesh make_line_mesh(const std::vector<double>& nodes, bool periodic = false);

} // namespace continua
