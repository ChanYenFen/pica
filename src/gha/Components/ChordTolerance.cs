using Grasshopper.Kernel;
using Rhino;

namespace Pica.Components;

/// <summary>How far a curve may be straightened when it is flattened to a polyline.</summary>
internal static class ChordTolerance
{
    // Rhino's own default model tolerance, used only when there is no document to
    // ask -- a test host, or a headless session.
    private const double NoDocument = 0.001;

    /// <summary>
    /// Turns the input into the tolerance to use: 0 takes the document's. False, with an
    /// error on the component, when it is negative.
    /// </summary>
    public static bool TryResolve(GH_Component c, ref double chordTol)
    {
        if (chordTol < 0.0)
        {
            c.AddRuntimeMessage(GH_RuntimeMessageLevel.Error, "Chord Tolerance cannot be negative.");
            return false;
        }
        if (chordTol == 0.0)
            chordTol = RhinoDoc.ActiveDoc?.ModelAbsoluteTolerance ?? NoDocument;
        return true;
    }
}
