<script context="module">
import { browser } from "$app/environment";
import { Badge, Icon, ListGroup, ListGroupItem, Tooltip } from "@sveltestrap/sveltestrap";
import { getToolURL, getFileSize, formatSize } from "$lib/utils";
const codeSamples = import.meta.glob("@/tools/**/examples/**/*.html", { query: "?raw", import: "default", eager: true });  // Import code samples dynamically!
</script>

<script>
import * as ZipJS from "@zip.js/zip.js";
import Playground from "$components/Playground.svelte";

export let data;
let busyDownload = false;

// Use stg CDN on staging and localhost
const isStg = browser && (location.hostname.startsWith("stg.") || location.hostname === "localhost");

$: ({ tool, version, usedBy } = data);
$: code = codeSamples[`../tools/${tool.name}/examples/${version.branch}.html`];
$: codeSample = isStg && code ? withStgEnv(code) : code;
$: wasiPrograms = (tool.programs || [tool.name]).filter(program => getFileSize(tool.name, version.version, `${program}.wasi.wasm`));

// Add `env: "stg"` to the Aioli config, whether or not the sample already passes options
function withStgEnv(code) {
	const start = code.indexOf("new Aioli([");
	if(start === -1)
		return code;

	// The tools array holds no nested arrays, so the next "]" closes it
	const end = code.indexOf("]", start + "new Aioli([".length);
	if(end === -1)
		return code;

	const rest = code.slice(end + 1);
	const options = rest.match(/^\s*,\s*\{/);
	if(options)
		return code.slice(0, end + 1) + options[0] + ` env: "stg",` + rest.slice(options[0].length);
	return code.slice(0, end + 1) + `, { env: "stg" }` + rest;
}

// What this program costs to download in total
function programSize(program) {
	let sum = 0;
	for(const extension of tool.files || ["js", "wasm"])
		sum += getFileSize(tool.name, version.version, `${program}.${extension}`) || 0;
	return sum;
}

// Download program files as a .zip file
async function downloadAsZip(program) {
	busyDownload = true;

	// Prepare zip file
	const blobWriter = new ZipJS.BlobWriter("application/zip");
	const zipWriter = new ZipJS.ZipWriter(blobWriter);

	// Download and zip up every file
	for(let extension of tool.files || ["js", "wasm"]) {
		const filename = `${program}.${extension}`;
		const url = getToolURL(tool.name, version.version, filename);
		const blob = await (await fetch(url)).blob();
		await zipWriter.add(filename, new ZipJS.BlobReader(blob));
	}
	await zipWriter.close();

	// Trigger download
	const anchorElement = document.createElement("a");
	anchorElement.href = URL.createObjectURL(await blobWriter.blob);
	anchorElement.download = `${program}-${version.version}.zip`;
	anchorElement.click();

	busyDownload = false;
}
</script>

<!-- Description -->
<p class="lead">
	{tool.description}
</p>

<!-- Sample Code (use `browser` check to skip SSR) -->
{#if browser && codeSample}
	<h5 class="mt-4">Sample Code</h5>
	<!-- Re-render Playground component when change tool -->
	{#key tool}
		<Playground code={codeSample} />
	{/key}
{/if}

<!-- List who relies on this package -->
{#if usedBy.length > 0}
	<h5 class="mt-4">Used By</h5>
	<ListGroup>
		{#each usedBy as t}
			<ListGroupItem tag="a" href={getToolURL(t.name, t.version)} action>{t.name} v{t.version}</ListGroupItem>
		{/each}
	</ListGroup>
{/if}

<!-- List dependencies -->
{#if (version.dependencies || []).length > 0}
	<h5 class="mt-4">Depends On</h5>
	<ListGroup>
		{#each version.dependencies as d}
			<ListGroupItem tag="a" href="{getToolURL(d.name, d.version)}" action>{d.name} v{d.version}</ListGroupItem>
		{/each}
	</ListGroup>
{/if}

<!-- Files to download -->
<h5 class="mt-4">
	Files
	<Tooltip target="info-files-{tool.name}">
		You don't need to download the files below if you use the Biowasm CDN. Click for details.
	</Tooltip>
	<!-- Tooltip doesn't work with SSR -->
	{#if browser}
		<a href="/documentation#no-cdn">
			<Icon id="info-files-{tool.name}" name="question-circle" class="text-muted" />
		</a>
	{/if}
</h5>
<div class="row row-cols-1 row-cols-md-2 row-cols-xl-3">
	{#each tool.programs || [tool.name] as program}
		<div class="col">
			<h6 class="mt-3">
				{program}
		
				<small class="text-muted fw-normal">{formatSize(programSize(program))}</small>

				<!-- Button to download all files for this program -->
				<span on:click={() => downloadAsZip(program)} on:keypress={() => downloadAsZip(program)}>
					<Badge class="ms-2" color={busyDownload ? "secondary" : "primary"} style="cursor: {busyDownload ? "default" : "pointer"}">
						<Icon name="download" />
						<span class="ps-1">Download as .zip</span>
					</Badge>
				</span>
			</h6>
			<ListGroup>
				{#each tool.files || ["js", "wasm"] as extension}
					<ListGroupItem tag="a" href={getToolURL(tool.name, version.version, `${program}.${extension}`)} action
						class="d-flex justify-content-between align-items-center">
						<span>{program}.{extension}</span>
						<small class="text-muted">{formatSize(getFileSize(tool.name, version.version, `${program}.${extension}`))}</small>
					</ListGroupItem>
				{/each}
			</ListGroup>
		</div>
	{/each}
</div>

<!-- WASI builds run outside the browser -->
{#if wasiPrograms.length > 0}
	<p class="mt-4 text-muted small">
		Need to run <strong>{tool.name}</strong> outside the browser? Download
		{#each wasiPrograms as program, i}
			<a href={getToolURL(tool.name, version.version, `${program}.wasi.wasm`)}>{program}.wasi.wasm</a>
			({formatSize(getFileSize(tool.name, version.version, `${program}.wasi.wasm`))}){i < wasiPrograms.length - 1 ? ", " : ""}
		{/each}
		and run {wasiPrograms.length > 1 ? "them" : "it"} on the command-line with wasmtime.
	</p>
{/if}
