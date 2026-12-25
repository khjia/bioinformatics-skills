# AI Writing Traces & Humanization Guide for Scientific Reviews

Peer reviewers at top plant and genomics journals (*JIPB*, *Molecular Plant*, *Nature Plants*, *New Phytologist*, *Plant Communications*) increasingly flag formulaic, LLM-polished review prose — even when AI language editing is transparently disclosed. Use this checklist to strip structural and lexical AI fingerprints while keeping rigorous, neutral third-person plural (`"we"`) academic register.

---

## 1. High-Alert Syntactic Templates (Must Be 0 in Final Text)

| AI Template | Why Reviewers Flag It | Human Academic Rewrite |
|---|---|---|
| `"not simply X, but Y"` / `"not merely X, but Y"` / `"not just X, but also Y"` | Classic LLM rhetorical contrast padding | State Y directly, or quantify both X and Y concretely. |
| `"does not by itself establish/prove/deliver..."` / `"does not automatically translate into..."` | Defensive generic caveat repeated across sections in place of real critique | Name the specific missing experiment or confounding factor (e.g., *"Closing a gap does not verify repeat copy number; read-depth and FISH checks are needed to detect collapsed arrays"*). |
| `"A complete genome provides X, but does not specify Y"` | Boilerplate section transition | Start directly with Y: *"Mapping cell-type-specific regulation requires pairing reference genomes with single-cell expression datasets."* |
| Frequent `"rather than"` (>2–3 per paper) | Binary contrast tic | Keep at most 1–2 genuine methodological contrasts (e.g., *"allele-dosage models rather than diploid approximations"*); rewrite others as direct statements. |
| Frequent `"alongside"` (>1–2 per paper) | Top LLM preposition tic in literature reviews (often 10–20× per draft!) | Replace with `"and"`, `"with"`, `"as well as"`, `"combined with"`, or split into two sentences. |
| Em dashes (`—`) in prose | Visual LLM signature when used repeatedly for parenthetical asides | Target **0 em dashes** in manuscript and response letter. Use commas, parentheses, colons, or separate sentences. |
| Superficial `"-ing"` participial tails (`"..., underscoring why..."`, `"..., highlighting the importance of..."`, `"..., illustrating how..."`) | Fakes analytical synthesis at the end of a factual sentence | Delete the tail, or promote it into a concrete mechanistic sentence (e.g., *"Both loci sat in duplicated intervals incomplete in earlier drafts."*). |

---

## 2. Banned AI Stock Vocabulary & Hype Verbs

Replace or cut these words unless quoting a paper title verbatim:

- **Metaphors & hype nouns**: `cornerstone`, `proving ground`, `genomic dark matter` (in headings), `tapestry`, `testament`, `landscape` (when abstract), `paradigm shift`, `high-value frontier`, `emerging frontiers`, `roadmap for the next decade`, `hallmark` (when repeated across headings/captions).
- **Inflated verbs & adjectives**: `revolutionize`, `transform` (keep *transformation* only for literal *Agrobacterium*/genetic transformation!), `unlock`, `unleash`, `delve`, `underscore`, `showcase`, `leverage`, `foster`, `pivotal`, `crucial`, `paramount`, `decisive`, `seamless`, `intricate`.
- **Copula avoidance**: `serves as` → `is`; `exemplifies` → `is`; `represents a` → `is a`.
- **Empty openers & transitions**: `Notably,`, `Importantly,`, `It is worth noting that`, `In recent years, X has attracted increasing attention`, `With the rapid development of...`, consecutive `Moreover, / Furthermore, / Additionally,`.

---

## 3. Paragraph Rhythm & Sentence-Length Discipline

Even after removing buzzwords, AI-assisted reviews often betray themselves through **monotonous paragraph architecture**:

1. **Eliminate the "Gerund-Subject Moral" paragraph closer**:
   - *AI drumbeat pattern*: `[Study A did X] + [Study B did Y] + [Integrating/Applying/Expanding Z will be essential/necessary/decisive/an immediate priority for future breeding.]`
   - *Fix*: Only outlook/bottleneck paragraphs should end with recommendations. Descriptive and analytical paragraphs should end on a concrete quantitative comparison, an exception, or a specific unresolved biological mechanism.
2. **Eliminate repeated `"Together, these studies show..."` / `"Taken together,..."` summaries**:
   -Target **0** occurrences across the manuscript. State the synthesis conclusion directly without the `"Together, these studies show"` throat-clearing.
3. **Split 65–105-word clause-stacked mega-sentences**:
   - Literature-review sentences packed with citations easily balloon past 75 words when chained with `while`, `whereas`, `which`, and `alongside`.
   - Break any prose sentence over ~45–50 words (unless it is a figure legend) into two crisp 18–32-word sentences, and mix in occasional short 10–15-word topic sentences (`"Published legume references fall into four distinct completeness tiers (Table 1)."`).
