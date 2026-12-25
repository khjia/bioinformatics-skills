# Manuscript, Word (`.docx`), Table & Figure Formatting Specification

Standard layout specifications used across *Journal of Integrative Plant Biology* (*JIPB*), *Molecular Plant*, *Plant Communications*, and Cell Press–style plant science reviews. All values below are verified against `ooxml_track_changes_engine.py` and production submission files.

---

## 1. Manuscript Section Architecture & Title Page

1. **Title Page**:
   - **Title**: concise, sentence-case, no unnecessary colons.
   - **Authors**: full names (`First-Name Last-Name`) with superscript affiliation numbers (`1,2*`).
   - **Affiliations**: numbered lines with full institution, city, postal code, and country.
   - **Corresponding authors**: `* Corresponding authors: Name (email) and Name (email)`.
   - **Running title**: 1 concise line (≤ 50 characters recommended for *JIPB*).
2. **Front Matter**:
   - **Abstract**: single unstructured paragraph (~200–250 words), defining abbreviations (e.g., `T2T`, `TE`, `eQTL`, `TWAS`) at first use.
   - **Keywords**: 6 alphabetically ordered, semicolon-separated keywords (`Keywords: ...; ...; ...`).
3. **Body & Back Matter**:
   - Introduction → Thematic Review Sections (numbered `1`, `1.1`, `1.2`, ... or unnumbered styled headings per target journal) → Conclusions & Priorities.
   - **Acknowledgements** (funding grants with exact grant codes) → **Competing interests** → **Author contributions** (author initials) → **Declaration of generative AI and AI-assisted technologies** (separating text language editing from programmatic vector figures) → **References**.
4. **References (Cell Press / *JIPB* Style)**:
   - List up to the **first 10 authors**, followed by `et al.` when >10 authors.
   - Format: `Surname, F.M., ..., and Surname, F.M. (Year[a/b]). Sentence-case article title with *italicized* species/genes. *Full Journal Name* Volume, page–page / articleID.`
   - **No trailing DOIs or URLs**; **no raw Crossref Title Case**; verify single space between journal name and volume (`*Plant Communications* 7, 102158.`).
   - Strict alphabetical sort key: `(normalized_surname_1, initials_1, year, suffix, surname_2)`.

---

## 2. Exact Word (`.docx`) OOXML Formatting

| Property | Manuscript (`Clean` & `TrackChanges`) | Response Letter (`Response_to_Reviewers.docx`) | Chinese Translation (`*_中文翻译稿.docx`) |
|---|---|---|---|
| **Page Size** | US Letter (`12240 × 15840` dxa) | US Letter (`12240 × 15840` dxa) | US Letter (`12240 × 15840` dxa) |
| **Page Margins** | Top/Bottom `1368` dxa (2.41 cm); Left/Right `1440` dxa (2.54 cm); Header/Footer `720` dxa | All sides `1152` dxa (2.03 cm) | Same as source manuscript |
| **Line Numbering** | Continuous: `<w:lnNumType w:countBy="1" w:restart="continuous"/>` | None | Optional / inherited from source |
| **Fonts** | `Times New Roman` (ASCII/hAnsi/cs) + `SimSun` (`eastAsia`) | `Times New Roman` + `SimSun` | `宋体` (`eastAsia`) + `Times New Roman` (Latin/species/genes) |
| **Body Font Size** | `12 pt` (`w:sz="24"`) | `11 pt` (`w:sz="22"`); reviewer quotes `10.5 pt` (`w:sz="21"`) | `11 pt` (`w:sz="22"`) |
| **Line Spacing** | 1.5× (`w:line="360"`, `w:lineRule="auto"`) | 1.15× (`w:line="276"`, `w:lineRule="auto"`) | ~1.42× (`w:line="340"`, `w:lineRule="auto"`) |
| **Alignment & Indent** | Justified (`both`); first-line indent `480` dxa (~2 chars); headings/captions/title `firstLine=0` | Justified (`both`); headings left-aligned; reviewer quotes shaded `#F3F4F6` with `#9CA3AF` left border (`sz=18`) | Justified (`both`); Chinese 2-char first-line indent (`firstLineChars="200"`) |
| **Reference Indent** | Hanging indent `left="480" hanging="480"`, `after="120"` | N/A | Kept verbatim in English from `Clean.docx` |
| **Track Changes** | Native `<w:ins>` / `<w:del>` with `w:id`, `w:author`, `w:date`; **0 nested nodes** | Clean (no Track Changes) | Clean (no Track Changes) |

---

## 3. Three-Line Academic Table Specification

Built automatically via `DocxRevisionEngine.build_three_line_table()`:

- **Width**: `5000 pct` (100% of printable page width) with explicit `tblGrid` / `tcW` column widths in `dxa`.
- **Borders** (classic scientific three-line table):
  - Top border: single, black `#000000`, `1.5 pt` (`w:sz="12"`).
  - Bottom border: single, black `#000000`, `1.5 pt` (`w:sz="12"`).
  - Header bottom border: single, black `#000000`, `1.0 pt` (`w:sz="8"`).
  - Inner horizontal row dividers: single, light gray `#BFBFBF`, `0.5 pt` (`w:sz="4"`).
  - Left, right, and inner vertical borders: **none**.
- **Header Row**: bold text, light cool-gray fill `#F2F4F8`, `<w:tblHeader/>` (repeats across page breaks).
- **Row Protection & Padding**: `<w:cantSplit/>` on every row; cell margins `top/bottom="70"`, `left/right="90"` dxa; cell font `8–9 pt` (`w:sz="16"`–`"18"`), line spacing `240`–`250`.
- **Caption**: bold title placed **above** the table with `<w:keepNext/>` so it never orphans from the table header.

---

## 4. Publication-Grade Vector Figure Specification

- **Canvas & Dual Export**: Always generate **both** editable vector `.pdf` (for journal production) and 300-DPI `.png` (for Word embedding in `word/media/image*.png`).
- **Printed Dimensions**: Double-column journal width **180 mm** (`510.236 pt`), height scaled proportionally (~105–120 mm).
- **Font Hierarchy (True Printed Points at 180 mm Width)**:
  - Minimum readable label: **4.4–4.8 pt** (strictly `>= 4 pt`).
  - Body / species / gene / callout labels: **5.0–6.5 pt**.
  - Card subheaders: **6.0–7.5 pt**.
  - Panel letters: bold parenthesized **`(A)`**, **`(B)`**, **`(C)`** at **9.8 pt** (~10 pt max).
  - **No top figure title** drawn inside the image canvas — the figure title lives exclusively in the caption below.
- **Typography & Kerning**:
  - PDF backend: Type1 `Helvetica` / `Helvetica-Bold` / `Helvetica-Oblique` / `Helvetica-BoldOblique`; PNG backend: `Arial` via GDI+ with `StringFormat::GenericTypographic` + `MeasureTrailingSpaces`.
  - When mixing italic and Roman segments on one line (e.g., `*Rhg1* CNV`, `*A. hypogaea* 4x`, `CNV (*Rhg1*)`), add **`+0.14 × font_size`** right-slant clearance after italic runs before Roman text/parentheses.
  - Subscripts/superscripts inside figures use explicit vertical offset (`N₂` instead of `N2`).
- **Visual Grammar & Palette**:
  - Restraint-driven scientific palette on pure white `#FFFFFF` background with `#F8FAFC` card fills and `#E2E8F0` hairlines: Slate Ink `#0F172A`, Muted `#475569`, Teal `#0D9488`, Blue `#2563EB`, Amber `#D97706`, Red `#DC2626`, Violet `#7C3AED`, Green `#16A34A`.
  - **Solid border/arrow** = established, empirically validated workflow; **dashed border/arrow** = emerging, untested, or prospective tool.
  - Always visually inspect every rendered `.png` via `read_file` before embedding it into Word.
