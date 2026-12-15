<script>
// Live minimap2 demo aligning editable reads to the human mitochondrial genome bundled in its .data file
import { onMount } from "svelte";
import { Icon } from "@sveltestrap/sveltestrap";
import CodeBlock from "$components/CodeBlock.svelte";

const TOOL = "minimap2/2.22";
const REFERENCE = "/minimap2/MT-human.fa";
// Reads are short enough to fit on one line. Smaller minimizers than the sr preset's -k21 -w11,
// which can't seed 40bp reads that carry an edit
const READ_LENGTH = 40;
const FLAGS = "-ax sr -k9 -w2";
const BASES = "ACGT";
// Same check Aioli makes (via wasm-feature-detect) to decide whether to load minimap2-simd
const SIMD_TEST = new Uint8Array([0,97,115,109,1,0,0,0,1,5,1,96,0,1,123,3,2,1,0,10,10,1,8,0,65,0,253,15,253,98,11]);

// Slices of MT-human.fa with one kind of edit each, checked against a native minimap2
const READS = `
>exact
GTAATCGATAAACCCCGATCAACCTCACCACCTCTTGCTC
>insertion
ATGGTGCAGCCGCTATTAAAGATGGTTCGTTTGTTCAACG
>deletion
CTAACATTACTGCAGGCCACCTCATGCACCTAATTGGAAG
>reverse
TATGGCTTTGAAGAAGGCGTGGGTACAGATGTGCAGGAAT
`.trim();

const CODE = `
<script src="https://biowasm.com/cdn/v3/aioli.js"><\/script>
<script type="module">
const CLI = await new Aioli(["${TOOL}"]);
const [reads] = await CLI.mount([{ name: "reads.fa", data: ">read1\\nACGT..." }]);
const sam = await CLI.exec(\`minimap2 ${FLAGS} ${REFERENCE} \${reads}\`);
<\/script>
`;

let reads = READS;
let status = "loading";  // loading, ready, running, error
let error = "";
let sam = "";
let samLines = [];  // [{ key, fields: [{ text, changed }] }]
$: samHeaders = samLines.filter(line => line.fields[0].text.startsWith("@"));
$: samRows = samLines.filter(line => !line.fields[0].text.startsWith("@"));
let nbAligned = 0;
let elapsed = null;
let showCode = false;
let copied = false;
let CLI;
let simd = false;
let slow = false;  // only show a busy state for slow runs, else it flickers
let genome = "";
let highlight;  // styled copy of the reads, shown behind the textarea
let nbRuns = 0;
let split = 30;  // width of the reads pane, in % of the card
let panes;
let dragging = false;

onMount(async () => {
	simd = WebAssembly.validate(SIMD_TEST);
	try {
		await loadScript("https://biowasm.com/cdn/v3/aioli.js");
		CLI = await new Aioli([TOOL], { printInterleaved: false });
		const fasta = await CLI.fs.readFile(REFERENCE, { encoding: "utf8" });
		genome = fasta.split("\n").filter(line => !line.startsWith(">")).join("").toUpperCase();
		status = "ready";
		run();
	} catch (e) {
		status = "error";
		error = e.message || String(e);
	}
});

async function run() {
	if(status === "running")
		return;
	status = "running";
	error = "";
	const timer = setTimeout(() => (slow = true), 300);
	try {
		// Remounting the same name doesn't overwrite it
		const [path] = await CLI.mount([{ name: `reads-${++nbRuns}.fa`, data: reads }]);
		const start = performance.now();
		const output = await CLI.exec(`minimap2 ${FLAGS} ${REFERENCE} ${path}`);
		elapsed = performance.now() - start;
		sam = output.stdout.split("\n").filter(line => !line.startsWith("@PG")).join("\n").trim();
		if(!sam.split("\n").some(line => !line.startsWith("@")))
			throw new Error("No reads found. Paste them in FASTA format: a >name line, then the sequence.");
		samLines = diffSAM(samLines, sam, ++nbAligned);
		status = "ready";
	} catch (e) {
		status = "error";
		error = e.message || String(e);
	} finally {
		clearTimeout(timer);
		slow = false;
	}
}

// Cut new reads from random spots in the genome, keeping edits mid-read so minimap2 can anchor them
function shuffle() {
	const randInt = (min, max) => Math.round(min) + Math.floor(Math.random() * (Math.round(max) - Math.round(min) + 1));
	const randBases = n => Array.from({ length: n }, () => BASES[randInt(0, 3)]).join("");
	const slice = n => {
		const start = randInt(0, genome.length - n);
		return genome.slice(start, start + n);
	};
	const complement = { A: "T", C: "G", G: "C", T: "A" };

	const insertionLength = randInt(1, 4);
	const insertion = slice(READ_LENGTH - insertionLength);
	const j = randInt(READ_LENGTH * 0.3, READ_LENGTH * 0.6);

	const deletionLength = randInt(1, 4);
	const deletion = slice(READ_LENGTH + deletionLength);
	const k = randInt(READ_LENGTH * 0.3, READ_LENGTH * 0.6);

	reads = Object.entries({
		exact: slice(READ_LENGTH),
		insertion: insertion.slice(0, j) + randBases(insertionLength) + insertion.slice(j),
		deletion: deletion.slice(0, k) + deletion.slice(k + deletionLength),
		reverse: slice(READ_LENGTH).split("").reverse().map(b => complement[b] || "N").join("")
	}).map(([name, seq]) => `>${name}\n${seq}`).join("\n");

	run();
}

async function copyCode() {
	await navigator.clipboard.writeText(CODE.trim());
	copied = true;
	setTimeout(() => (copied = false), 1500);
}

// Flag each field that differs from the same read's line in the previous run
function diffSAM(previous, sam, run) {
	const before = Object.fromEntries(previous.map(line => [line.fields[0].text, line.fields.map(f => f.text)]));
	return sam.split("\n").map((line, i) => {
		const fields = line.split("\t");
		const old = before[fields[0]];
		return {
			key: `${run}-${i}`,
			fields: fields.map((text, j) => ({ text, changed: old !== undefined && old[j] !== text }))
		};
	});
}

function loadScript(src) {
	if(window.Aioli)
		return Promise.resolve();
	return new Promise((resolve, reject) => {
		const script = document.createElement("script");
		script.src = src;
		script.onload = resolve;
		script.onerror = () => reject(new Error(`Could not load ${src}`));
		document.head.appendChild(script);
	});
}

function setSplit(percent) {
	split = Math.min(85, Math.max(15, percent));
}

function startDrag(evt) {
	evt.preventDefault();
	evt.target.setPointerCapture(evt.pointerId);
	dragging = true;
}

function drag(evt) {
	if(!dragging)
		return;
	const box = panes.getBoundingClientRect();
	setSplit((evt.clientX - box.left) / box.width * 100);
}

function nudge(evt) {
	if(evt.key === "ArrowLeft")
		setSplit(split - 2);
	else if(evt.key === "ArrowRight")
		setSplit(split + 2);
}

function handleKeydown(evt) {
	if((evt.metaKey || evt.ctrlKey) && evt.key === "Enter" && status !== "loading" && status !== "running") {
		evt.preventDefault();
		run();
	}
}

</script>

<div class="card shadow-sm">
	<div class="card-header d-flex flex-wrap align-items-center justify-content-between gap-2 bg-white">
		<span class="small fw-semibold text-nowrap">
			<Icon name="lightning-charge-fill" class="text-warning" />
			<span class="d-none d-sm-inline">Live demo:</span><span class="d-sm-none">Demo:</span> <code>minimap2</code> <span class="d-none d-sm-inline">in your browser</span>
			{#if simd}
				<span class="badge text-bg-success fw-normal ms-1" title="Your browser supports WebAssembly SIMD, so this runs the vectorized build of minimap2">SIMD <span class="d-none d-sm-inline">enabled</span></span>
			{/if}
		</span>
		<div class="d-flex gap-1 flex-shrink-0">
			<button class="btn btn-sm btn-outline-secondary py-0 text-nowrap" on:click={shuffle} disabled={!genome || slow} title="New random reads">
				<span class="d-none d-sm-inline me-1">Shuffle</span><Icon name="shuffle" />
			</button>
			<button class="btn btn-sm btn-primary py-0 text-nowrap" on:click={run} disabled={status === "loading" || slow}>
				Align <Icon name="play-fill" />
			</button>
		</div>
	</div>

	<div class="card-body p-0 d-flex flex-column">
		<div class="d-flex flex-column flex-sm-row flex-grow-1" bind:this={panes}>
			<div class="pane input d-flex flex-column" style="--split: {split}%">
				<label class="small text-muted px-3 py-1" for="demo-reads">Reads (edit them!)</label>
				<!-- A textarea can't style part of its text, so its text is transparent and a styled copy sits behind it -->
				<div class="editor position-relative flex-grow-1">
					<pre class="reads highlight" aria-hidden="true" bind:this={highlight}>{#each reads.split("\n") as line}{#if line.startsWith(">")}<span class="name">{line}</span>{:else}{line}{/if}{"\n"}{/each}</pre>
					<textarea
						id="demo-reads"
						class="reads"
						spellcheck="false"
						bind:value={reads}
						on:keydown={handleKeydown}
						on:scroll={evt => highlight.scrollTo(evt.target.scrollLeft, evt.target.scrollTop)}
					></textarea>
				</div>
			</div>
			<!-- svelte-ignore a11y-no-noninteractive-tabindex a11y-no-noninteractive-element-interactions -->
			<div
				class="divider d-none d-sm-block"
				class:dragging
				role="separator"
				aria-orientation="vertical"
				aria-label="Resize panes"
				aria-valuenow={Math.round(split)}
				tabindex="0"
				on:pointerdown={startDrag}
				on:pointermove={drag}
				on:pointerup={() => (dragging = false)}
				on:pointercancel={() => (dragging = false)}
				on:keydown={nudge}
			></div>
			<div class="pane d-flex flex-column bg-body-tertiary">
				<span class="small text-muted px-3 py-1">SAM output (vs. human mtDNA)</span>
				{#if sam}
					<!-- Out of the flow, so more output scrolls instead of making the box taller -->
					<div class="position-relative flex-grow-1">
					<div class="sam position-absolute top-0 start-0 h-100 ps-3 pt-1 pb-2">
						{#each samHeaders as line (line.key)}
							<div class="text-body-secondary">{line.fields.map(field => field.text).join(" ")}</div>
						{/each}
						<!-- A table only to line the columns up: the 11 mandatory fields, then the optional tags together -->
						<table>
							<tbody>
								{#each samRows as line (line.key)}
									<tr>
										{#each line.fields.slice(0, 11) as field}<td><span class:changed={field.changed}>{field.text}</span></td>{/each}
										<td>{#each line.fields.slice(11) as field}<span class="me-2" class:changed={field.changed}>{field.text}</span>{/each}</td>
									</tr>
								{/each}
							</tbody>
						</table>
					</div>
					</div>
				{:else}
					<div class="flex-grow-1 small text-muted fst-italic px-3 pt-1">Loading minimap2…</div>
				{/if}
			</div>
		</div>

		{#if status === "error"}
			<div class="text-danger small border-top px-3 py-2">{error}</div>
		{/if}
	</div>

	<div class="card-footer bg-white d-flex align-items-center justify-content-between small">
		<span class="text-muted">
			{#if elapsed !== null}
				Aligned in {Math.round(elapsed)} ms. Your data never left your browser.
			{/if}
		</span>
		<button class="btn btn-link btn-sm p-0 ms-2 text-nowrap text-decoration-none" on:click={() => (showCode = !showCode)}>
			<Icon name="code-slash" /> <span class="text-decoration-underline">{showCode ? "Hide" : "Show"} code</span>
		</button>
	</div>
	{#if showCode}
		<div class="code position-relative px-3 pb-1">
			<CodeBlock code={CODE} />
			<button class="copy btn btn-sm btn-light border py-0 px-1 position-absolute" on:click={copyCode} title="Copy to clipboard" aria-label="Copy to clipboard">
				<Icon name={copied ? "check-lg" : "clipboard"} class={copied ? "text-success" : ""} />
			</button>
		</div>
	{/if}
</div>

<style>
.editor {
	min-height: 0;
}

/* The textarea and the copy behind it need identical text layout to line up */
.reads {
	position: absolute;
	inset: 0;
	/* Stops short of the pane's right edge, so scrolled text doesn't touch it */
	width: calc(100% - 1rem);
	height: 100%;
	margin: 0;
	/* No top padding: the looser lines and nudged names already leave a gap under the label */
	padding: 0 0 0.375rem 1rem;
	border: 0;
	font-family: var(--bs-font-monospace);
	font-size: 12px;
	line-height: 1.5;
	/* Wrap rather than scroll on narrow screens */
	white-space: pre-wrap;
	word-break: break-all;
	scrollbar-gutter: stable;
}

.highlight {
	overflow: hidden;
	color: var(--bs-body-color);
}

/* A textarea's lines are all the same height, so the gap under each sequence comes from looser
   lines with the names nudged down towards their own sequence */
.name {
	position: relative;
	top: 0.1em;
	font-weight: bold;
	color: var(--bs-primary);
}

textarea.reads {
	resize: none;
	outline: 0;
	background: transparent;
	color: transparent;
	caret-color: var(--bs-body-color);
}

/* iOS Safari zooms the page when focusing an input with text under 16px */
@media (max-width: 767.98px) {
	.reads {
		font-size: 16px;
	}
}

.pane {
	min-width: 0;
	height: 160px;
}

/* Stacked on phones, where each read wraps onto two lines */
.input {
	height: 200px;
}

/* Side by side from here up: just tall enough for the label and the four reads */
@media (min-width: 576px) {
	.pane {
		flex: 1 1 0;
		height: auto;
		min-height: 200px;
	}
}

/* Side by side, the reads pane is narrow and reads scroll sideways, so SAM gets the room */
@media (min-width: 576px) {
	.input {
		flex: 0 0 var(--split);
	}
	.reads {
		white-space: pre;
	}
}

/* Wider than it looks so it's easy to grab, and it overlaps the panes instead of taking room */
.divider {
	position: relative;
	z-index: 1;
	flex: 0 0 9px;
	margin: 0 -4.5px;
	cursor: col-resize;
	touch-action: none;
	background: linear-gradient(var(--bs-primary), var(--bs-primary)) center / 0 100% no-repeat;
}

.divider:hover, .divider:focus-visible, .divider.dragging {
	background-size: 2px 100%;
	outline: 0;
}

/* Long SAM rows scroll sideways instead of wrapping, so columns stay readable */
/* Fades out, and the keyed #each restarts it on every run */
.changed {
	border-radius: 2px;
	animation: flash 2.5s ease-out;
}

@keyframes flash {
	from { background: rgba(255, 193, 7, 0.6); }
	to { background: transparent; }
}

.sam {
	font-family: var(--bs-font-monospace);
	font-size: 12px;
	width: calc(100% - 1rem);
	overflow: auto;
	white-space: nowrap;
}

.sam td {
	padding: 0 1rem 0 0;
}

.copy {
	top: 0.35rem;
	right: calc(1rem + 0.35rem);
}

.code :global(pre) {
	font-size: 11px;
	/* CodeBlock's p-3 is a utility class, hence the !important */
	padding: 0.5rem 0.75rem !important;
	margin-bottom: 0.5rem;
}
</style>
