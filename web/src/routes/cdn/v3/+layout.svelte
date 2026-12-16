<script>
import { goto } from "$app/navigation";
import { page } from "$app/stores";
import { Badge, Breadcrumb, BreadcrumbItem, Button, Icon } from "@sveltestrap/sveltestrap";
import CONFIG from "@/biowasm.json";
import { formatCount } from "$lib/utils";

export let data;

$: ({ tool, version } = $page.params);
$: title = !tool ? "Packages" : `Run ${tool}${!version ? "" : " " + version} in the browser`;
$: description = !tool
	? `${nbPackages} bioinformatics tools compiled to WebAssembly and hosted on a free CDN, ready to run in the browser.`
	: `Run ${tool} in the browser with WebAssembly, already compiled and hosted on the free biowasm CDN. ${CONFIG.tools.find(t => t.name === tool)?.description}`;

// Newest first, for the version picker
$: versions = [...(CONFIG.tools.find(t => t.name === tool)?.versions || [])].reverse().map(v => v.version);

$: hasSimd = (CONFIG.tools.find(t => t.name === tool)?.programs || []).some(p => p.endsWith("-simd"));

// Count for the index page; same set the table lists
const nbPackages = CONFIG.tools.filter(t => t.listed !== false).length;

$: repo = getRepo(tool, version);

// Where to browse the source this version was built from. Each host spells its "browse a
// tag" URL differently, and Savannah isn't browsable at its git:// clone URL at all.
function getRepo(tool, version) {
	const config = CONFIG.tools.find(t => t.name === tool);
	const branch = (config?.versions || []).find(v => v.version === version)?.branch;
	if(!config?.url || !branch)
		return null;

	const base = config.url.replace(/\.git$/, "");
	const { hostname } = new URL(config.url);

	if(hostname === "github.com")
		return { href: `${base}/tree/${branch}`, icon: "github", host: "GitHub" };
	if(hostname.includes("gitlab"))
		return { href: `${base}/-/tree/${branch}`, icon: "gitlab", host: "GitLab" };
	if(hostname === "git.savannah.gnu.org")
		return { href: `https://git.savannah.gnu.org/cgit/${base.split("/").pop()}.git/tree/?h=${branch}`, icon: "git", host: "Savannah" };
	return { href: base, icon: "git", host: hostname };
}
</script>

<svelte:head>
	<title>{title} | Biowasm</title>
	<meta name="description" content={description} />
	<meta property="og:title" content="{title} | Biowasm" />
	<meta property="og:description" content={description} />
</svelte:head>

<div class="d-flex justify-content-between align-items-start">
<h4>
	<!-- Keep the description close to the tool name -->
	<Breadcrumb listClassName={tool ? "mb-0" : ""}>
		<BreadcrumbItem>
			{#if tool == null}
				Packages
				<small class="fs-6 fw-normal text-muted ms-2">{nbPackages} packages{#if data.nbDownloads}<span class="mx-1">&bullet;</span>{formatCount(data.nbDownloads)} downloads{/if}</small>
			{:else}
				<a href="{CONFIG.url}">Packages</a>
			{/if}
		</BreadcrumbItem>

		{#if tool}
			<BreadcrumbItem>
				{#if version == null}
					{tool}
				{:else}
					<a href="{CONFIG.url}/{tool}">{tool}</a>
				{/if}

				{#if hasSimd}
					<span class="text-small align-middle">
						<Badge pill color="success opacity-75" class="ms-1 fw-normal" title="Works with or without SIMD: the faster SIMD build loads automatically if your browser supports it">simd</Badge>
					</span>
				{/if}

				<!-- Total across versions -->
				{#if data.nbDownloads !== null}
					<span class="text-small align-middle">
						<Badge pill color="secondary" class="ms-1">
							{data.nbDownloads.toLocaleString()} downloads
						</Badge>
					</span>
				{/if}
			</BreadcrumbItem>
		{/if}

		{#if version}
			<BreadcrumbItem>
				{#if versions.length > 1}
					<select class="form-select form-select-sm d-inline-block w-auto align-middle" aria-label="Version"
						value={version} on:change={evt => goto(`${CONFIG.url}/${tool}/${evt.target.value}`)}>
						{#each versions as v, i}
							<option value={v}>{v}{i === 0 ? " (latest)" : ""}</option>
						{/each}
					</select>
				{:else}
					{version}
				{/if}
			</BreadcrumbItem>
		{/if}
	</Breadcrumb>
</h4>

<!-- Link to the exact tag or commit this version was built from -->
{#if repo}
	<!-- Icon only on phones, to leave the row to the breadcrumb -->
	<Button outline color="primary" size="sm" class="flex-shrink-0 text-nowrap ms-2" href={repo.href} target="_blank" rel="noopener noreferrer"
		title="Open in {repo.host}" aria-label="Open in {repo.host}">
		<Icon name={repo.icon} /> <span class="d-none d-sm-inline">Open in {repo.host}</span>
	</Button>
{/if}
</div>

<slot />

<style>
.text-small {
	font-size: 0.6em;
}
</style>
