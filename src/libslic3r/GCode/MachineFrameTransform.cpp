#include "MachineFrameTransform.hpp"
#include "../BoundingBox.hpp"
#include "../Geometry.hpp"

#include <boost/log/trivial.hpp>

#include <cmath>

namespace Slic3r {

Vec3d MachineFrameTransform::build_volume_max(const PrintConfig &config)
{
    BoundingBoxf bbox_bed(config.printable_area.values);
    return Vec3d(bbox_bed.max.x(), bbox_bed.max.y(), config.printable_height.value);
}

Transform3d MachineFrameTransform::gcode_axis_remap(const PrintConfig &config)
{
    const int r[3] = { int(config.gcode_remap_x.value),
                       int(config.gcode_remap_y.value),
                       int(config.gcode_remap_z.value) };
    if (r[0] == 0 && r[1] == 1 && r[2] == 2)
        return Transform3d::Identity();

    // Only Rev modes need the build volume; skip the bed bbox otherwise so a config
    // without a printable area still yields a usable remap.
    Vec3d vmax = Vec3d::Zero();
    if (r[0] >= 6 || r[1] >= 6 || r[2] >= 6)
        vmax = build_volume_max(config);

    Matrix3d linear = Matrix3d::Zero();
    Vec3d    trans  = Vec3d::Zero();
    for (int i = 0; i < 3; ++i) {
        const int src = r[i] % 3;
        if (r[i] < 3)      linear(i, src) =  1.;
        else if (r[i] < 6) linear(i, src) = -1.;
        else             { linear(i, src) = -1.; trans[i] = vmax[src]; }
    }

    Transform3d remap = Transform3d::Identity();
    remap.linear()      = linear;
    remap.translation() = trans;
    return remap;
}

bool MachineFrameTransform::init_from_config(const PrintConfig &config)
{
    m_active            = false;
    m_transform         = Transform3d::Identity();
    m_transform_inverse = Transform3d::Identity();

    if (!config.belt_printer.value)
        return false;

    // The machine-frame transform is derived from the single belt tilt (axis +
    // angle) that also drives the pre-slice mesh rotation.  Expert decouple lets
    // the machine-frame angle differ from the slicing rotation; otherwise both
    // use belt_slice_rotation_angle.
    const BeltRotationAxis axis = config.belt_slice_rotation.value;
    if (axis == BeltRotationAxis::None || axis == BeltRotationAxis::Z)
        return false; // Z is an in-plane spin: no machine-frame tilt.

    const double angle_deg = config.belt_frame_tilt_decouple.value
        ? config.belt_frame_tilt_angle.value
        : config.belt_slice_rotation_angle.value;
    if (std::abs(angle_deg) <= EPSILON)
        return false;

    const double angle_rad = Geometry::deg2rad(angle_deg);
    const double sin_a      = std::sin(angle_rad);
    if (std::abs(sin_a) <= EPSILON)
        return false;
    const double cot_a   = std::cos(angle_rad) / sin_a;
    const double inv_sin = 1.0 / std::abs(sin_a);

    // Express the tilt in the Cartesian frame the back-transform produces, where the
    // axis roles follow from the tilt axis alone: height is always Z, and the belt-feed
    // axis is Y for a tilt about X (the gantry tilts in the YZ plane) or X for a tilt
    // about Y.  The established belt-printer convention is then
    //   machine gantry = height / sin(a)
    //   machine belt   = belt +/- height * cot(a)
    // with the sign following the rotation sense of the pre-slice mesh rotation.
    // Note cot/sin, not tan/cos: the two coincide at 45 degrees, so a test at that
    // angle cannot tell the complementary formulas apart.
    const int belt_axis = (axis == BeltRotationAxis::X) ? 1 : 0;
    Matrix3d shear = Matrix3d::Identity();
    Matrix3d scale = Matrix3d::Identity();
    shear(belt_axis, 2) = (axis == BeltRotationAxis::X) ? cot_a : -cot_a; // belt from height
    scale(2, 2)         = inv_sin;                                        // height (gantry)

    // Apply shear first, then scale (the historical default ShearThenScale order:
    // result = scale * shear * p).  The scale leaves the belt axis alone, so the shear
    // still reads the unscaled height.
    Transform3d cartesian = Transform3d::Identity();
    cartesian.linear() = scale * shear;

    // The g-code axis remap runs BEFORE this stage (BeltGCodeWriter::to_machine_coords),
    // so re-express the Cartesian transform in the remapped frame: R * cartesian * R^-1.
    // Applied to an already-remapped point q = R p this yields R * (cartesian * p) — the
    // correct machine coordinate for ANY remap, including the Rev-mode translation (the
    // shear then pivots about the right origin).  For the conventional belt swap
    // (Y = +Z, Z = +Y with an X tilt) the conjugate reduces to a cot(a) shear of Z from
    // Y and a 1/sin(a) scale of Y — the mapping every shipped belt profile relies on.
    const Transform3d remap = gcode_axis_remap(config);
    Transform3d combined = cartesian;
    if (std::abs(remap.linear().determinant()) > EPSILON) {
        combined = remap * cartesian * remap.inverse();
    } else {
        // A remap that drops an axis (two outputs reading the same input) has no inverse.
        // The G-code is unusable either way; fall back to the un-conjugated transform
        // rather than propagating NaNs into every emitted coordinate.
        BOOST_LOG_TRIVIAL(error) << "Belt printer: gcode_remap_{x,y,z} is not invertible; "
                                    "the machine-frame tilt cannot be mapped onto the machine axes.";
    }

    if (combined.isApprox(Transform3d::Identity()))
        return false;

    m_transform         = combined;
    m_transform_inverse = combined.inverse();
    m_active            = true;
    return true;
}

Vec3d MachineFrameTransform::apply(const Vec3d &pos) const
{
    if (!m_active)
        return pos;
    return m_transform * pos;
}

Vec3d MachineFrameTransform::apply_inverse(const Vec3d &pos) const
{
    if (!m_active)
        return pos;
    return m_transform_inverse * pos;
}

} // namespace Slic3r
