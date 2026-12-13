<script context="module">
import { goto } from "$app/navigation";
import { page } from "$app/stores";
import { Badge, Input, Table } from "@sveltestrap/sveltestrap";
import { getToolURL, getFileSize, formatSize } from "$lib/utils";
import Sparkline from "$components/Sparkline.svelte";

// Labels for the "language" field in biowasm.json
const LANGUAGES = { c: "C/C++", rust: "Rust", go: "Go", nim: "Nim" };
</script>

<script>
export let data = { tools: [], downloads: {}, weekly: {} };

// State
let sortColumn = "downloads";
let sortDirection = "desc";

// Filters live in the URL so a filtered view can be linked to
$: query = $page.url.searchParams.get("q") || "";
$: selected = {
	category: $page.url.searchParams.getAll("category"),
	language: $page.url.searchParams.getAll("language"),
	simd: $page.url.searchParams.getAll("simd"),
	wasi: $page.url.searchParams.getAll("wasi")
};

$: listed = data.tools.filter(d => d.listed !== false);
// Biggest category first, counted over every listed tool so the order stays put while filtering
$: categoryCounts = listed.flatMap(t => t.categories || []).reduce((counts, c) => ({ ...counts, [c]: (counts[c] || 0) + 1 }), {});
$: categories = Object.keys(categoryCounts).sort((a, b) => categoryCounts[b] - categoryCounts[a] || a.localeCompare(b));

// Sidebar filters: options are [value, label]. Several values in one filter match any of them.
// Filters with the same label share a heading
$: filters = [
	{ key: "category", label: "Category", options: categories.map(c => [c, c]), values: t => t.categories || [] },
	{ key: "language", label: "Language", options: Object.entries(LANGUAGES), values: t => [getLanguage(t)] },
	{ key: "simd", label: "Features", options: [["1", "SIMD build"]], values: t => hasSimd(t) ? ["1"] : [] },
	{ key: "wasi", label: "Features", options: [["1", "WASI build"]], values: t => hasWasi(t) ? ["1"] : [] }
];

// Tools that pass every filter. `skip` leaves one filter out, to count what each of its options would match
$: matching = skip => listed
	.filter(t => matchesQuery(t, query))
	.filter(t => filters.every(f => f === skip || !selected[f.key].length || f.values(t).some(v => selected[f.key].includes(v))));

// Sort tools. Download totals come from the server load, so the default sort by downloads
// is already right on first render instead of reshuffling once stats arrive
$: tools = matching().sort((a, b) => {
	let diff = 0;

	if(sortColumn === "downloads") {
		diff = getNbDownloads(a) - getNbDownloads(b);
	} else if(sortColumn === "size") {
		diff = (getSize(a) || 0) - (getSize(b) || 0);
	} else if(sortColumn === "language") {
		diff = getLanguage(a).localeCompare(getLanguage(b));
	} else {
		diff = a[sortColumn].localeCompare(b[sortColumn]);
	}

	return diff * (sortDirection === "asc" ? 1 : -1);
});

// Utilities
// A tool ships SIMD if it publishes a "-simd" variant of one of its programs.
// Aioli picks that variant automatically when the browser supports it.
function hasSimd(tool) {
	return (tool.programs || []).some(p => p.endsWith("-simd"));
}

// A tool has a WASI build if its latest version ships a <program>.wasi.wasm
function hasWasi(tool) {
	return getPrograms(tool).some(p => getFileSize(tool.name, tool.versions.at(-1).version, `${p}.wasi.wasm`));
}

// Only Rust, Go and Nim tools set "language" in biowasm.json
function getLanguage(tool) {
	return tool.language || "c";
}

// Programs a package ships. "-simd" builds aren't listed: Aioli swaps one in for the program
// you asked for, so e.g. bwa ships bwa and bwa-simd but you only ever call bwa
function getPrograms(tool) {
	return (tool.programs || [tool.name]).filter(p => !p.endsWith("-simd"));
}

// What one program of this tool costs to download, at its latest version. Not the sum across
// programs: each is a standalone module, so you only ever fetch the one you asked for
function getSize(tool) {
	const version = tool.versions.at(-1).version;
	const program = getPrograms(tool)[0];
	let sum = 0;
	for(const file of tool.files || ["js", "wasm"])
		sum += getFileSize(tool.name, version, `${program}.${file}`) || 0;
	return sum || null;
}

// Match on program names too, otherwise searching "bgzip" or "hmmsearch" finds nothing even
// though htslib and hmmer ship them
function matchesQuery(tool, query) {
	if(!query)
		return true;
	const q = query.toLowerCase();
	return tool.name.toLowerCase().includes(q)
		|| (tool.description || "").toLowerCase().includes(q)
		|| getPrograms(tool).some(p => p.toLowerCase().includes(q));
}

function setParam(key, value) {
	const url = new URL($page.url);
	if(value)
		url.searchParams.set(key, value);
	else
		url.searchParams.delete(key);
	goto(url, { replaceState: true, keepFocus: true, noScroll: true });
}

function toggleParam(key, value) {
	const url = new URL($page.url);
	if(url.searchParams.has(key, value))
		url.searchParams.delete(key, value);
	else
		url.searchParams.append(key, value);
	goto(url, { replaceState: true, keepFocus: true, noScroll: true });
}

function getNbDownloads(tool) {
	return data.downloads?.[tool.name] || 0;
}

function sortBy(col) {
	sortColumn = col;
	if(sortDirection === "asc")
		sortDirection = "desc";
	else
		sortDirection = "asc";
}
</script>

<div class="row">
	<!-- Filters: side by side on phones, a sidebar on wider screens -->
	<div class="col-md-3 col-xl-2 d-flex flex-wrap gap-4 d-md-block mb-3">
		{#each [...new Set(filters.map(f => f.label))] as heading}
			<div class="mb-md-3">
				<div class="small text-muted mb-1">{heading}</div>
				{#each filters.filter(f => f.label === heading) as f}
					{@const pool = matching(f)}
					{#each f.options as [value, label]}
						<label class="d-flex align-items-center gap-2 small py-1">
							<input type="checkbox" class="form-check-input m-0" checked={selected[f.key].includes(value)}
								on:change={() => toggleParam(f.key, value)} />
							{label}
							<span class="text-muted ms-auto">{pool.filter(t => f.values(t).includes(value)).length}</span>
						</label>
					{/each}
				{/each}
			</div>
		{/each}
	</div>

	<div class="col-md-9 col-xl-10">
		<div class="d-flex flex-wrap align-items-center gap-3 mb-3">
			<Input
				type="search"
				placeholder="Search tools and descriptions"
				value={query}
				on:input={evt => setParam("q", evt.target.value)}
				class="w-auto flex-grow-1" />

			<!-- Hidden but still takes up its space, so nothing moves when a filter is picked -->
			<span class="text-muted small text-nowrap" class:invisible={!query && !filters.some(f => selected[f.key].length)}>
				{tools.length} of {listed.length} packages
				<button type="button" class="btn btn-link btn-sm p-0 ms-1 align-baseline"
					on:click={() => goto($page.url.pathname, { replaceState: true, noScroll: true })}>clear filters</button>
			</span>
		</div>

		<Table hover responsive>
			<thead>
				<tr>
					<th width="20%" on:click={() => sortBy("name")}>Name</th>
					<th>Description</th>
					<th width="10%" class="d-none d-md-table-cell" on:click={() => sortBy("language")}>Language</th>
					<th width="10%" class="d-none d-md-table-cell">Latest</th>
					<th width="10%" class="d-none d-md-table-cell" on:click={() => sortBy("size")}>Size</th>
					<th width="18%" on:click={() => sortBy("downloads")}>Downloads</th>
				</tr>
			</thead>
			<tbody>
				{#each tools as t}
					{@const toolURL = getToolURL(t.name, t.versions.at(-1).version)}
					{@const programs = getPrograms(t)}
					<tr on:click={evt => {
						// Support Cmd+Click on table row
						if(evt.metaKey)
							window.open(toolURL, '_blank');
						else
							goto(toolURL);
					}}>
						<td class="text-primary fw-bold">
							{t.name}
							{#if programs.length > 1}
								<span class="text-muted fw-normal" title="{programs.length} programs in this package">({programs.length})</span>
							{/if}
							{#if hasSimd(t)}
								<Badge pill color="success opacity-75" class="ms-1 fw-normal" title="Works with or without SIMD: the faster SIMD build loads automatically if your browser supports it">simd</Badge>
							{/if}
						</td>
						<td>{t.description}</td>
						<td class="text-nowrap d-none d-md-table-cell">{LANGUAGES[getLanguage(t)]}</td>
						<td class="d-none d-md-table-cell">{t.versions.at(-1).version}</td>
						<td class="text-muted text-nowrap d-none d-md-table-cell" title={programs.length > 1 ? "Download size of one program" : ""}>{formatSize(getSize(t))}</td>
						<td>
							<div class="d-flex align-items-center justify-content-between gap-2">
								{getNbDownloads(t).toLocaleString()}
								{#if data.weekly?.[t.name]}
									<span class="d-none d-md-block" title="Weekly downloads over the last year">
										<Sparkline values={data.weekly[t.name]} width={80} />
									</span>
								{/if}
							</div>
						</td>
					</tr>
				{/each}
			</tbody>
		</Table>
	</div>
</div>

<style>
	td { cursor: pointer; }
</style>
