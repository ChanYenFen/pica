using System.Collections.Generic;
using Grasshopper.Kernel.Types;
using Rhino.Geometry;

namespace Pica.Components;

/// <summary>
/// A planned path together with the line grid it lies on: what Resample On Lattice needs
/// besides its own steps. Plan Coverage and Plan Coverage Outside make one; nothing else should.
/// </summary>
/// <remarks>
/// The runs are in the working plane's coordinates, as the native plan returns them, and the
/// grid is the one they were planned on, so the resample can never be given another spacing
/// or angle than the fills were laid with. Immutable: shared, never copied.
/// </remarks>
internal sealed class Coverage
{
    public Coverage(Plane plane, double spacing, double angle, double phase,
                    IReadOnlyList<(Point2d[] points, bool travel)> runs)
    {
        Plane = plane;
        Spacing = spacing;
        Angle = angle;
        Phase = phase;
        Runs = runs;
    }

    /// <summary>The working plane the runs are measured in.</summary>
    public Plane Plane { get; }

    /// <summary>Line spacing, angle (radians, in the plane) and phase of the line grid.</summary>
    public double Spacing { get; }
    public double Angle { get; }
    public double Phase { get; }

    /// <summary>The path's pieces in order: a fill's rows, or a travel.</summary>
    public IReadOnlyList<(Point2d[] points, bool travel)> Runs { get; }
}

/// <summary>Carries a <see cref="Coverage"/> along a wire. Not saved with the file.</summary>
internal sealed class CoverageGoo : GH_Goo<Coverage>
{
    public CoverageGoo() { }

    public CoverageGoo(Coverage value) : base(value) { }

    public override bool IsValid => Value != null;
    public override string TypeName => "Coverage";
    public override string TypeDescription => "A planned path with the line grid it lies on, from Plan Coverage or Plan Coverage Outside.";

    public override IGH_Goo Duplicate() => new CoverageGoo(Value);

    public override string ToString()
        => Value == null ? "Null coverage"
         : $"Coverage ({Value.Runs.Count} pieces, spacing {Value.Spacing:G4})";
}
