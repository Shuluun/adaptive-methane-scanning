# Extract the supplied slide template's embedded Comfortaa for local PDF QA.
$ErrorActionPreference = 'Stop'
$workspace = (Resolve-Path -LiteralPath (Join-Path $PSScriptRoot '../..')).Path
$template = Join-Path $workspace 'outputs/adaptive_vs_fixed_slides_20261202_001/Shulun_Gao_Adaptive_vs_Fixed_20261202.pptx'
$destination = Join-Path $workspace 'outputs/mirico_decomp_20261206_001/_slide_qa/Comfortaa-Regular.ttf'

Add-Type -TypeDefinition @'
using System;
using System.Runtime.InteropServices;
using System.Text;

public static class EmbeddedTemplateFont {
    [UnmanagedFunctionPointer(CallingConvention.Winapi)]
    private delegate uint ReadProc(IntPtr stream, IntPtr buffer, uint size);

    [DllImport("t2embed.dll")]
    private static extern int TTLoadEmbeddedFont(
        out IntPtr handle, uint flags, out uint privilegeStatus, uint privileges,
        out uint status, ReadProc read, IntPtr source, IntPtr familyWin,
        IntPtr familyMac, IntPtr info);

    [DllImport("t2embed.dll")]
    private static extern int TTDeleteEmbeddedFont(IntPtr handle, uint flags, out uint status);

    [DllImport("gdi32.dll")]
    private static extern IntPtr CreateCompatibleDC(IntPtr dc);

    [DllImport("gdi32.dll", CharSet=CharSet.Unicode)]
    private static extern IntPtr CreateFont(
        int height, int width, int escapement, int orientation, int weight,
        uint italic, uint underline, uint strike, uint charset, uint outPrecision,
        uint clip, uint quality, uint pitch, string family);

    [DllImport("gdi32.dll")]
    private static extern IntPtr SelectObject(IntPtr dc, IntPtr value);

    [DllImport("gdi32.dll", CharSet=CharSet.Unicode)]
    private static extern int GetTextFace(IntPtr dc, int count, StringBuilder face);

    [DllImport("gdi32.dll", CharSet=CharSet.Unicode)]
    private static extern uint GetGlyphIndices(
        IntPtr dc, string text, int count, [Out] ushort[] indices, uint flags);

    [DllImport("gdi32.dll")]
    private static extern uint GetFontData(
        IntPtr dc, uint table, uint offset, [Out] byte[] target, uint length);

    [DllImport("gdi32.dll")]
    private static extern bool DeleteObject(IntPtr value);

    [DllImport("gdi32.dll")]
    private static extern bool DeleteDC(IntPtr dc);

    public static byte[] Extract(byte[] encoded, string title) {
        int position = 0;
        ReadProc read = delegate(IntPtr stream, IntPtr target, uint requested) {
            int count = Math.Min(encoded.Length - position, checked((int)requested));
            Marshal.Copy(encoded, position, target, count);
            position += count;
            return (uint)count;
        };
        const uint privateLoad = 1;
        IntPtr handle;
        uint privilege, status;
        int result = TTLoadEmbeddedFont(out handle, privateLoad, out privilege, 0,
            out status, read, IntPtr.Zero, IntPtr.Zero, IntPtr.Zero, IntPtr.Zero);
        if (result != 0 || handle == IntPtr.Zero) {
            throw new InvalidOperationException("Private font load returned " + result);
        }

        IntPtr dc = IntPtr.Zero;
        IntPtr font = IntPtr.Zero;
        IntPtr previous = IntPtr.Zero;
        try {
            dc = CreateCompatibleDC(IntPtr.Zero);
            font = CreateFont(-45, 0, 0, 0, 400, 0, 0, 0, 1, 0, 0, 0, 0, "Comfortaa");
            previous = SelectObject(dc, font);
            var face = new StringBuilder(100);
            GetTextFace(dc, face.Capacity, face);
            if (!String.Equals(face.ToString(), "Comfortaa", StringComparison.Ordinal)) {
                throw new InvalidOperationException("GDI selected font " + face);
            }

            var indices = new ushort[title.Length];
            uint glyphCount = GetGlyphIndices(dc, title, title.Length, indices, 1);
            if (glyphCount != title.Length || Array.IndexOf(indices, (ushort)0xFFFF) >= 0) {
                throw new InvalidOperationException("Required title glyphs unavailable");
            }

            uint size = GetFontData(dc, 0, 0, null, 0);
            if (size == 0 || size == UInt32.MaxValue) {
                throw new InvalidOperationException("GDI returned no TrueType data");
            }
            var decoded = new byte[size];
            if (GetFontData(dc, 0, 0, decoded, size) != size ||
                decoded[0] != 0 || decoded[1] != 1 || decoded[2] != 0 || decoded[3] != 0) {
                throw new InvalidOperationException("Decoded data missing TrueType SFNT signature");
            }
            Console.WriteLine("Face={0}; title glyph coverage={1}/{2}; EOT bytes={3}; SFNT bytes={4}",
                face, glyphCount, title.Length, position, size);
            return decoded;
        } finally {
            if (previous != IntPtr.Zero) SelectObject(dc, previous);
            if (font != IntPtr.Zero) DeleteObject(font);
            if (dc != IntPtr.Zero) DeleteDC(dc);
            TTDeleteEmbeddedFont(handle, 0, out status);
        }
    }
}
'@

$archive = [IO.Compression.ZipFile]::OpenRead($template)
try {
    $encoded = [IO.MemoryStream]::new()
    $entry = $archive.GetEntry('ppt/fonts/font1.fntdata').Open()
    try {
        $entry.CopyTo($encoded)
        $title = 'Where does the adaptive gain come from? Real-facility evidence'
        $fontBytes = [EmbeddedTemplateFont]::Extract($encoded.ToArray(), $title)
    } finally {
        $entry.Dispose()
        $encoded.Dispose()
    }
} finally {
    $archive.Dispose()
}

$file = [IO.File]::Open($destination, [IO.FileMode]::CreateNew, [IO.FileAccess]::Write)
try {
    $file.Write($fontBytes, 0, $fontBytes.Length)
} finally {
    $file.Dispose()
}
Get-FileHash -LiteralPath $destination -Algorithm SHA256
