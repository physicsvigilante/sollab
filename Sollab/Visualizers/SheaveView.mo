within Sollab.Visualizers;
model SheaveView
  "Planar pulley sheave disc with chord-sagitta clearance and optional kinematic rotation marker"
  import SI = Modelica.Units.SI;
  import Shape = Modelica.Mechanics.MultiBody.Visualizers.Advanced.Shape;
  import Modelica.Constants.pi;

  parameter SI.Radius R(min = 1e-4) = 0.25 "Groove centerline radius";
  parameter SI.Radius ropeRadius(min = 1e-4) = 0.015 "Visual rope radius (used for sagitta clearance)";
  parameter Integer nArcSegments(min = 4) = 12 "Arc chord segments (used for sagitta clearance)" annotation(Evaluate = true);
  parameter SI.Length thickness(min = 1e-4) = 0.06 "Axial thickness of sheave disc";
  parameter Real color[3] = {74, 108, 148} "Sheave disc RGB color in [0, 255]";
  parameter Real hubColor[3] = {48, 70, 96} "Hub axle RGB color in [0, 255]";
  parameter Real spokeColor[3] = {235, 240, 246} "Kinematic rotation spoke RGB color in [0, 255]";
  parameter Boolean showSpoke = false "Show radial rotation marker at angle phi" annotation(Evaluate = true);
  parameter Boolean visible = true "Render this sheave disc, hub, and spoke" annotation(Evaluate = true);
  parameter SI.Position zOffset = 0 "Out-of-plane z offset";

  SI.Position center[2] "Pulley center {x, y} in world plane";
  SI.Angle phi "Optional display rotation angle (for kinematic spoke marker)";
  SI.Angle wrap "Current wrap angle (for sagitta display clearance)";

protected
  SI.Radius chordMidRadius;
  SI.Radius discRadius;
  SI.Radius hubRadius;
  Shape disc(
    shapeType = "cylinder",
    r = {center[1], center[2], zOffset - thickness / 2},
    lengthDirection = {0, 0, 1},
    widthDirection = {1, 0, 0},
    length = thickness,
    width = 2 * discRadius,
    height = 2 * discRadius,
    color = color,
    specularCoefficient = 0.4) if visible;
  Shape hub(
    shapeType = "cylinder",
    r = {center[1], center[2], zOffset - 0.65 * thickness},
    lengthDirection = {0, 0, 1},
    widthDirection = {1, 0, 0},
    length = 1.3 * thickness,
    width = 2 * hubRadius,
    height = 2 * hubRadius,
    color = hubColor,
    specularCoefficient = 0.5) if visible;
  Shape spoke(
    shapeType = "box",
    r = {center[1], center[2], zOffset + 0.52 * thickness},
    lengthDirection = {cos(phi), sin(phi), 0},
    widthDirection = {-sin(phi), cos(phi), 0},
    length = 0.85 * discRadius,
    width = max(0.08 * R, 0.015),
    height = 0.16 * thickness,
    color = spokeColor,
    specularCoefficient = 0.5) if visible and showSpoke;

equation
  // Chord-sagitta clearance (Roll2RollDynamics WebWrap technique):
  // Inscribed nArcSegments chords over wrap <= 2*pi dip to radius R*cos(wrap/(2*nArcSegments)).
  // Keep drawn disc inside chordMidRadius - ropeRadius when R and nArcSegments support the 0.2*R floor.
  chordMidRadius = R * cos(min(max(abs(wrap), 0.0), 2 * pi) / (2 * nArcSegments));
  if visible then
    assert(chordMidRadius - ropeRadius >= 0.2 * R,
      "SheaveView: visual ropeRadius is too large relative to R and nArcSegments for sagitta clearance; increase nArcSegments or reduce ropeRadius",
      AssertionLevel.warning);
  end if;
  discRadius = max(chordMidRadius - 1.1 * ropeRadius, 0.2 * R);
  hubRadius = min(0.2 * discRadius, 0.05);

  annotation(
    Documentation(info = "<html>
<p>Renders a planar pulley sheave disc and axle pin centered at <code>center</code>.
Applies chord-sagitta clearance (adapted from Roll2RollDynamics <code>WebWrap</code>)
to avoid chord penetration whenever <code>R*cos(wrap/(2*nArcSegments)) - ropeRadius &gt;= 0.2*R</code>
(warns if the minimum disc-size floor overrides clearance).</p>
</html>"));
end SheaveView;
