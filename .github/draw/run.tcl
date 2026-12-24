# Runs OpenCascade's DRAW tests for shkeetz-tests.yml: every group but the display ones, into $env(DRAW_RESULTS).
# The cases left out one by one are those of OpenCascade's own CI, .github/actions/testgrid/testlinuxclang.tcl.
set exclude {
  "v3d" "vselect" "opengl" "opengles2" "opengles3" "vtk"
  "bugs caf bug31075"
  "bugs caf bug31546"
  "bugs fclasses bug6143"
  "bugs fclasses bug25574"
  "bugs fclasses bug29064"
  "bugs fclasses bug7287_3"
  "bugs fclasses bug7287_5"
  "bugs moddata_2 bug712_2"
  "bugs moddata_1 bug20627"
  "collections n arrayMove"
  "lowalgos intss bug565"
  "lowalgos intss bug567_1"
  "lowalgos intss bug23972"
  "lowalgos intss bug29910_2"
  "boolean bopfuse_simple ZP6"
  "boolean gdml_private B5"
  "bugs modalg_1 bug19071"
  "bugs modalg_5 bug25199"
}
testgrid -exclude {*}[join $exclude ,] -outdir $env(DRAW_RESULTS)
exit
