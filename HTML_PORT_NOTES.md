<img src="logo/rustitch_icon.svg" alt="Rustitch" width="72" align="right">

# HTML report port (step 3) — notes

Goal: `report.html` + `report/{reads,templates,recombined-templates}/*.html` byte-identical to C# except the
volatile parts: `Generated at <timestamp>`, the batchfile path + SHA256 shown in the Batch File tab (identical
when Rust runs the same batchfile copy, `tests/golden/batch/r1/<set>.txt`), the `REPORTGENERATETIME` placeholder
and the version string (`1.5.0+defd442` in the golden; Rust writes its own). C# asides are deterministic (r1 == r2).

## HtmlGenerator (hecklib.html_generator 0.0.17) behaviour

Established by decompiling only `HtmlBuilder`/`XmlBuilder` with ilspycmd (user states the package shares Stitch's
MIT license; the NuGet package itself declares none). No code copied, behaviour summarised:

- Output is a plain string buffer, no whitespace/indentation added. Attributes are passed as raw text.
- `heading` = attribute text: if null/whitespace → nothing, else one space + text.
- `Open(tag, heading)` → `<tag{heading}>`; `Close(tag)` → `</tag>` (checks nesting).
- `Empty(tag, heading)` → `<tag{heading}/>`.
- `OpenAndClose(tag, heading, string)` → `<tag{heading}>{HtmlEncode(content)}</tag>`;
  `OpenAndClose(tag, heading, builder)` → open + builder + close.
- `Content(s)` → `HtmlEncode(s)`; `UnsafeContent(s)` → raw. `new HtmlBuilder(s)` = Content(s);
  `new HtmlBuilder(tag, s)` = OpenAndClose(tag, "", s).
- `HtmlEncode` = `System.Web.HttpUtility.HtmlEncode` (= WebUtility.HtmlEncode on .NET Core): `<`→`&lt;`,
  `>`→`&gt;`, `&`→`&amp;`, `"`→`&quot;`, `'`→`&#39;`, chars U+00A0..U+00FF → `&#N;`, surrogate pairs → `&#N;`.
- `UserHelp(title, content)` → `<button type='button' class='user-help'><span class='mark'>?</span><div class='content'><h3>{enc(title)}</h3>{content}</div></button>`.
- `TagWithHelp(tag, title, help, classes, extra)`: classes → ` class='{trim}'` or ""; **extra is dropped when
  non-blank and becomes a single space when blank** (bug) → `<tag{classes}{ }>{enc(title)}` + UserHelp + `</tag>`.
- `CopyData(title, help)` → `<button type='button' class='user-help copy-data'><span class='mark'>Copy Data</span><div class='content'><h3>{enc(title)}</h3>{help or ""}<h4>Preview</h4><pre class='example'>Loading example...</pre><i>Click on the button to copy the data to your clipboard.</i></div></button>`.
- `Collapsible(id, name, content, state)`: **process-wide static counter** `n += 1`;
  `<input type='checkbox' id='collapsible-n'[ checked]/><label for='collapsible-n'>{name}</label><div class='collapsible' id='{id}'><div class='clear-fix'></div>{content}</div>`.
- `H(level)` → h1..h6 (others h6). Tag names = enum names (lower case).
- `SvgBuilder` = same base with SVG tags.

## Formats to check against .NET 8
`G3`, `G4`, `P2` (en-GB, group separators in P), interpolated doubles (shortest round-trip), `{i:G3}` on ints.

## Findings while reading the C# HTML code (to port as-is)

- Only TM template lists are sorted in place by the HTML (CreateSegmentTable); recombined tables use FindAll copies.
- Asides (read/template/recombined) are generated after the main page, in parallel in C# but deterministic.
- Collapsible counter is static: main page numbering only (asides do not use Collapsible).
- `item.Key == (IGap)new None()` compares interfaces by reference → always false → None gap key becomes ("", 0).
- `CreateTemplateAside` opens `<div id='{id} class='info-block template-info'>` (missing quote) — keep.
- CDR table rows: `GroupBy(Sequence).OrderBy(Key)` = culture (ICU) string order.
- DensityCurve bandwidth `Math.Pow(n, -1 / 5)` = n^0 (integer division) → h = 0.9 * min(stdev, iqr/1.34).
- Phylogenetic tree: built in TemplateMatching on the template order *before* the Recombine sort (leaf Index =
  original index = Location.TemplateIndex); outgroup = random sequence from `new Random(42)` (Knuth subtractive,
  .NET Net5Compat seeded algorithm) over Blosum62 keys, length = round-half-even(avg template length).
  `Remodel` is pre-order (node before children); MatchSets are mutated during the DataTree remodel.
- Included files shown in the Batch File tab: HashSet insertion order (depth first, nested includes before the
  including file); name "Included"; batchfile name "Batchfile"; SHA256 lower hex of the file bytes.
- `{x:P}` = P2 (en-GB), `ToString("P0")` for the ambiguity threshold.
