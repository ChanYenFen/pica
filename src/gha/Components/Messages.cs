using System.Collections.Generic;
using System.Linq;

namespace Pica.Components;

internal static class Messages
{
    private const int MaxListed = 20;

    /// <param name="indices">Input positions of what was skipped.</param>
    /// <param name="what">Singular noun phrase, e.g. "null or degenerate curve".</param>
    /// <param name="rest">
    /// Past participle for what happened to the others, e.g. "sorted", "classified".
    /// </param>
    public static string Skipped(IReadOnlyList<int> indices, string what, string rest)
        => $"Skipped {indices.Count} {what}(s) at input index {Listed(indices)}. The rest were {rest}.";

    /// <summary>The first items, and how many more there are.</summary>
    public static string Listed<T>(IReadOnlyList<T> items, string separator = ", ")
    {
        string listed = string.Join(separator, items.Take(MaxListed));
        return items.Count > MaxListed ? $"{listed}{separator}… ({items.Count - MaxListed} more)" : listed;
    }

    /// <summary>Why a region's curves were refused, from <see cref="Native.CoverageCore.Rings"/>.</summary>
    public static string BadRings(IReadOnlyList<(int index, string why)> rejected)
        => "Unusable curve(s), by input index: " +
           Listed(rejected.Select(r => $"{r.index} {r.why}").ToList(), "; ") +
           ". One region is one input, so nothing was computed.";

    /// <summary>Why fill curves were refused, from <see cref="Native.CoverageCore.Lines"/>.</summary>
    public static string BadLines(IReadOnlyList<(int index, string why)> rejected)
        => "Unusable fill curve(s), by input index: " +
           Listed(rejected.Select(r => $"{r.index} {r.why}").ToList(), "; ") +
           ". Their order is their meaning, so nothing was computed.";

    /// <summary>
    /// Text for an input larger than any measured one. Post it as a Remark, not a
    /// Warning: nothing is wrong.
    /// </summary>
    public static string AboveTestedLimit(int n, string items, int limit)
        => $"{n:N0} {items} is above the largest measured input ({limit:N0}); timing beyond it is untested.";

    /// <summary>
    /// A Remark for an input left unconnected. Such inputs are Optional, so that an empty
    /// component stays grey instead of Grasshopper's own yellow warning.
    /// </summary>
    public static string NotConnected(string input) => $"Connect {input} to compute.";

    public const string LoadFailedPrefix = "pica_core native call failed: ";
}
