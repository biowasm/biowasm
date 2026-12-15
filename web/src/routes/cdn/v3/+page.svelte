<script context="module">
import { goto } from "$app/navigation";
import { page } from "$app/stores";
import { Badge, Icon, Input, Table } from "@sveltestrap/sveltestrap";
import { getToolURL, getFileSize, formatSize } from "$lib/utils";
import Sparkline from "$components/Sparkline.svelte";

// Labels for the "language" field in biowasm.json
const LANGUAGES = { c: "C/C++", rust: "Rust", go: "Go", nim: "Nim" };

// 2160170 -> "2.2M", 101011 -> "101K"
const COMPACT = new Intl.NumberFormat("en", { notation: "compact" });
</script>

<script>
export let data = { tools: [], downloads: {}, weekly: {} };

// State
let sortColumn = "downloads";
let sortDirection = "desc";
let showFilters = false;  // phones only: wider screens always show them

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

$: nbSelected = filters.reduce((n, f) => n + selected[f.key].length, 0);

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

<div class="layout packages">
	<div class="search d-flex gap-2 mb-3">
		<Input
			type="search"
			placeholder="Search tools and descriptions"
			value={query}
			on:input={evt => setParam("q", evt.target.value)}
			class="w-auto flex-grow-1" />

		<button type="button" class="btn btn-outline-secondary d-md-none" class:active={showFilters} aria-expanded={showFilters}
			on:click={() => (showFilters = !showFilters)}>
			<Icon name="funnel" /> Filters{nbSelected ? ` (${nbSelected})` : ""}
		</button>
	</div>

	<span class="count text-muted small text-nowrap mb-3" class:inactive={!query && !nbSelected}>
		{tools.length} of {listed.length} packages
		<button type="button" class="btn btn-link btn-sm p-0 ms-1 align-baseline"
			on:click={() => goto($page.url.pathname, { replaceState: true, noScroll: true })}>clear filters</button>
	</span>

	<div class="filters d-md-block" class:d-none={!showFilters}>
		{#each [...new Set(filters.map(f => f.label))] as heading}
			<div class="mb-3">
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

	<div class="results">
		<Table hover responsive>
			<thead>
				<tr>
					<th class="name" on:click={() => sortBy("name")}>Name</th>
					<th class="d-none d-sm-table-cell">Description</th>
					<th width="10%" class="d-none d-md-table-cell" on:click={() => sortBy("language")}>Language</th>
					<th width="10%" class="d-none d-md-table-cell">Latest</th>
					<th width="10%" class="d-none d-md-table-cell" on:click={() => sortBy("size")}>Size</th>
					<th width="14%" on:click={() => sortBy("downloads")}>Downloads</th>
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
							<!-- Phones have no room for a description column, so it goes under the name -->
							<div class="d-sm-none small fw-normal text-body-secondary">{t.description}</div>
						</td>
						<td class="d-none d-sm-table-cell">{t.description}</td>
						<td class="text-nowrap d-none d-md-table-cell">{LANGUAGES[getLanguage(t)]}</td>
						<td class="d-none d-md-table-cell">{t.versions.at(-1).version}</td>
						<td class="text-muted text-nowrap d-none d-md-table-cell" title={programs.length > 1 ? "Download size of one program" : ""}>{formatSize(getSize(t))}</td>
						<td>
							<div class="d-flex align-items-center justify-content-between gap-2">
								<span title={getNbDownloads(t).toLocaleString()}>{COMPACT.format(getNbDownloads(t))}</span>
								{#if data.weekly?.[t.name]}
									<span class="d-none d-md-block" title={data.weekly[t.name].length > 1 ? `Weekly downloads over the last ${data.weekly[t.name].length} weeks` : "Downloads last week"}>
										<Sparkline values={data.weekly[t.name]} width={80} />
									</span>
								{:else}
									<span class="d-none d-md-block text-center" style="width: 80px">
										<span class="badge rounded-pill bg-primary-subtle text-primary" title="No downloads yet">New</span>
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

	.results { font-size: 0.9375rem; }
	.results th, .results td { padding: 0.4375rem 0.5rem; }

	/* Not on phones, where the name column also holds the description and takes what's left */
	@media (min-width: 576px) {
		th.name { width: 20%; }
	}

	/* Phones: search, then the filters once opened (in two columns), then the count and the table */
	.layout {
		display: grid;
		grid-template-columns: minmax(0, 1fr);
		grid-template-areas: "search" "filters" "count" "results";
	}
	.search { grid-area: search; }
	.filters { grid-area: filters; columns: 2; column-gap: 2rem; }
	.filters > div { break-inside: avoid; }
	.count { grid-area: count; }
	.count.inactive { display: none; }
	.results { grid-area: results; }

	/* Wider screens: the filters are a sidebar next to the search and the table */
	@media (min-width: 768px) {
		.layout {
			grid-template-columns: 11rem minmax(0, 1fr) auto;
			grid-template-rows: auto 1fr;
			grid-template-areas: "filters search count" "filters results results";
			column-gap: 2rem;
		}
		.filters { columns: auto; }
		.count { align-self: center; }
		/* Hidden but still takes up its space, so the search box keeps its width when a filter is picked */
		.count.inactive { display: inline; visibility: hidden; }
	}

	/* Only the rows scroll: everything above them is pinned where it already sits.
	   66px = navbar, 1.5rem = gap under it, 3.3rem = title, 38px + 1rem = search box and the gap under it */
	@media (min-width: 992px) {
		:global(body:has(.packages)) {
			--title-top: calc(66px + 1.5rem);
			--search-top: calc(var(--title-top) + 3.3rem);
			--head-top: calc(var(--search-top) + 38px + 1rem);
		}
		/* No bounce past the first and last row */
		:global(html:has(.packages)) { overscroll-behavior-y: none; }
		:global(body:has(.packages) .navbar) { position: sticky; top: 0; z-index: 2; }
		:global(.container:has(> .packages) > :first-child) { position: sticky; top: var(--title-top); height: 3.3rem; z-index: 2; }
		.search, .count, .filters { position: sticky; top: var(--search-top); z-index: 2; }
		.count { align-self: start; line-height: 38px; }
		/* The filters scroll on their own in a window too short for them */
		.filters { align-self: start; max-height: calc(100vh - var(--search-top) - 1rem); overflow-y: auto; }
		th { position: sticky; top: var(--head-top); z-index: 2; }
		/* Bootstrap's wrapper scrolls sideways, which would stop the column names from sticking to the window */
		.results :global(.table-responsive) { overflow: visible; }
		/* Collapsed borders stay behind when a cell sticks, so the line under the column names would scroll away */
		.results :global(table) { border-collapse: separate; border-spacing: 0; }
		/* White sheet behind the pinned parts, so rows don't show through the gaps between them */
		.packages::before { content: ""; position: fixed; inset: 0 0 auto; height: var(--head-top); background: var(--bs-body-bg); z-index: 1; }
	}
</style>
