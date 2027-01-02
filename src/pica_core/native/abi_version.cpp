// abi_version.cpp
// The version of this library's binary interface. Both wrappers read it at
// load time and refuse a binary whose number differs from their own.
//
// Bump it when an exported signature changes, or an export is added or
// removed, together with its two copies:
//   ABI_VERSION  in src/pica_core/native_bridge.py
//   AbiVersion   in src/gha/Native/NativeLibraryLoader.cs

#if defined(_WIN32)
    #define DLL_EXPORT __declspec(dllexport)
#else
    #define DLL_EXPORT __attribute__((visibility("default")))
#endif

extern "C" {

// 2: point_in_curve added.
// 3: point_in_curve lost its out_projected argument. The caller already holds
//    that point -- it projects into the plane before calling.
// 4: point_in_curves added.
// 5: coverage_hatch_region, coverage_plan and the coverage_result_*
//    functions added.
// 6: the coverage exports' link accepts ONE_WAY_SEAMS (2). The signatures
//    did not change; a version-5 binary would refuse 2 with its link error.
// 7: resample_on_lattice added.
// 8: coverage_plan's result gained the visible parts of each travel
//    (fields 11-13). No signature changed; a version-7 binary has no such
//    fields, and a wrapper reading them must not load it.
// 9: coverage_plan_outside added; its result adds field 14, the parts of
//    the cells it split.
// 10: coverage_hatch_along, coverage_plan_along and
//    coverage_plan_outside_along added. Every coverage result gains field 16,
//    each line's point count; field 3 holds x y per point, which for the
//    two-point lines of the other exports is laid out as before.
// 11: curve_spacing added.
// 12: warp_points added.
DLL_EXPORT int pica_abi_version() {
    return 12;
}

} // extern "C"
