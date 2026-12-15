include(FetchContent)

if(EXISTS ${PROJECT_SOURCE_DIR}/third_party/doctest/doctest/doctest.h)
  add_library(doctest INTERFACE)
  add_library(doctest::doctest ALIAS doctest)
  target_include_directories(doctest INTERFACE ${PROJECT_SOURCE_DIR}/third_party/doctest)
else()
  # doctest v2.4.11 declares a CMake minimum older than 3.5, which CMake 4.x
  # rejects outright. This is CMake's documented escape hatch; it only relaxes
  # the policy check for the fetched subproject declared below.
  if(CMAKE_VERSION VERSION_GREATER_EQUAL 4.0)
    set(CMAKE_POLICY_VERSION_MINIMUM 3.5)
  endif()
  FetchContent_Declare(doctest
    GIT_REPOSITORY https://github.com/doctest/doctest.git
    GIT_TAG v2.4.11
    GIT_SHALLOW TRUE)
  # Test-only dependency: keep doctest's install() rules out of GeomCore's
  # install tree. This must be a CACHE entry with FORCE because doctest's own
  # cmake_minimum_required(VERSION 3.0) resets CMP0077, so its option() call
  # would ignore a plain variable and re-default DOCTEST_NO_INSTALL to OFF.
  set(DOCTEST_NO_INSTALL ON CACHE BOOL "Skip installing the fetched doctest" FORCE)
  FetchContent_MakeAvailable(doctest)
endif()

set(GEOM_TEST_SOURCES
  support/test_main.cpp
  unit/test_smoke.cpp
  unit/core_result_test.cpp
  unit/numeric_expansion_test.cpp
  unit/predicates2_orient_test.cpp
  unit/predicates2_incircle_test.cpp
  unit/core_handle_arena_test.cpp
  unit/primitives_test.cpp
  unit/curves_test.cpp
  unit/analytic_curve_test.cpp
  unit/analytic_surface_test.cpp
  unit/brep_topology_test.cpp
  unit/solid_editor_test.cpp
  unit/brep_euler_ops_test.cpp
  unit/brep_pcurve2d_test.cpp
  unit/brep_polyline_curve_test.cpp
  unit/brep_face_uv_test.cpp
  unit/brep_curved_volume_test.cpp
  unit/brep_trim_face_test.cpp
  unit/curved_boolean_qa18_test.cpp
    unit/brep_arc_heal_test.cpp
  unit/brep_heal_test.cpp
  unit/brep_heal_curved_test.cpp
  unit/brep_editor_heal_test.cpp
  unit/brep_assemble_curved_test.cpp
  unit/brep_box_test.cpp
  unit/brep_cylinder_test.cpp
  unit/brep_cone_sphere_test.cpp
  unit/brep_torus_test.cpp
  unit/brep_validate_test.cpp
  unit/brep_shell_test.cpp
  unit/brep_assemble_test.cpp
  unit/brep_boolean_solid_test.cpp
  unit/brep_boolean_solid_errors_test.cpp
  unit/brep_boolean_curved_test.cpp
  unit/curved_boolean_qa14_test.cpp
  unit/curved_boolean_qa17_test.cpp
  unit/boolean_solid_curved_report_test.cpp
  unit/brep_tolerance_test.cpp
  unit/brep_face_intersect_test.cpp
  unit/brep_face_query_test.cpp
  unit/brep_planar_cut_test.cpp
  unit/brep_inside_test.cpp
  unit/plane_frame_test.cpp
  unit/mass_properties_test.cpp
  unit/tessellate_planar_test.cpp
  unit/tessellate_curved_test.cpp
  unit/surfaces_test.cpp
  unit/hull2d_test.cpp
  unit/delaunay2_test.cpp
  unit/bvh_test.cpp
  unit/coverage_gaps_test.cpp
  unit/brep_coverage_test.cpp
  unit/polygon2_test.cpp
  unit/kdtree_test.cpp
  unit/triangulate2_test.cpp
  unit/arrangement2_test.cpp
  unit/boolean2_test.cpp
  unit/cdt2_test.cpp
  unit/qa_concurrency_test.cpp
  unit/ssi_surface_test.cpp
  unit/ssi_patch_test.cpp
  unit/ssi_tri_tri_test.cpp
  unit/ssi_solver_test.cpp
  unit/ssi_degenerate_test.cpp
  unit/ssi_test.cpp
  unit/brep_split_solid_test.cpp
  unit/brep_mesh_inside_test.cpp
  unit/trimmed_domain_test.cpp
  unit/trimmed_cdt_test.cpp
  unit/tessellate_trimmed_test.cpp
  unit/chamfer_test.cpp
  unit/fillet_test.cpp
  unit/shell_test.cpp
  unit/blend_qa_test.cpp
  unit/half_space_test.cpp
  unit/fillet_prism_test.cpp
  unit/fillet_box_rounded_test.cpp
  unit/sweep_path_test.cpp
  unit/faceted_mesh_test.cpp
  unit/sweep_test.cpp
  unit/loft_test.cpp
  unit/faceted_certificate_test.cpp
  unit/nurbs_edge_sampling_test.cpp
  unit/curved_profile_test.cpp
  unit/nurbs_projection_test.cpp
  unit/nurbs_distance_test.cpp
  unit/nurbs_curve_distance_test.cpp
  unit/nurbs_curve_segment_test.cpp
  unit/nurbs_heal_test.cpp
  unit/heal_coincidence_test.cpp
  unit/heal_curve_guard_test.cpp
  unit/nurbs_assemble_test.cpp
  unit/nurbs_tessellate_test.cpp
  unit/nurbs_measure_test.cpp
  unit/boolean_nurbs_plane_test.cpp
  unit/boolean_nurbs_cylinder_test.cpp
  unit/boolean_nurbs_cone_test.cpp
unit/boolean_nurbs_closed_chain_test.cpp
  unit/boolean_nurbs_closed_nurbs_chain_test.cpp
  unit/nurbs_edge_solid_test.cpp
  unit/nurbs_profile_prism_test.cpp
  unit/curved_section_closed_test.cpp
  unit/nurbs_profile_loft_test.cpp
  unit/extrude_test.cpp
)

list(APPEND GEOM_TEST_SOURCES integration/m0_exit_test.cpp)

add_executable(geom_tests ${GEOM_TEST_SOURCES})
target_link_libraries(geom_tests PRIVATE geom_core doctest::doctest)
# doctest forward-declares std::ostream by default; MSVC then fails to compile
# CHECK on std::string_view (its operator<< needs the real <ostream>). Ask
# doctest to include the standard headers instead of forward-declaring them.
target_compile_definitions(geom_tests PRIVATE DOCTEST_CONFIG_USE_STD_HEADERS)
if(MSVC)
  # The curved-boolean test translation unit instantiates enough geometry
  # templates, plus doctest, to exceed the default object section limit in
  # Debug builds.
  target_compile_options(geom_tests PRIVATE /bigobj)
endif()
add_test(NAME geom_tests COMMAND geom_tests)
