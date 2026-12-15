<script context="module">
import { browser } from "$app/environment";
import { ListGroup, ListGroupItem } from "@sveltestrap/sveltestrap";
import Playground from "$components/Playground.svelte";
import CodeBlock from "$components/CodeBlock.svelte";
import { getToolURL, withStgEnv } from "$lib/utils";
const codeSamples = import.meta.glob("@/tools/**/examples/**/*.html", { query: "?raw", import: "default", eager: true });
</script>

<script>
export let data;

// Use stg CDN on staging and localhost
const isStg = browser && (location.hostname.startsWith("stg.") || location.hostname === "localhost");

// Example of the newest version that has one
$: code = [...data.tool.versions].reverse().map(v => codeSamples[`../tools/${data.tool.name}/examples/${v.branch}.html`]).find(Boolean);
</script>

<!-- Description -->
<p class="text-muted">
	{data.tool.description}
</p>

{#if code}
	<h5>Run {data.tool.name} in the browser</h5>
	{#if browser}
		<!-- Re-render Playground component when change tool -->
		{#key data.tool}
			<Playground code={isStg ? withStgEnv(code) : code} />
		{/key}
	{:else}
		<!-- Server-rendered so crawlers see the code -->
		<CodeBlock {code} />
	{/if}
{/if}

<h5>Versions</h5>

<ListGroup>
	{#each [...data.tool.versions].reverse() as version}
		<ListGroupItem tag="a" href={getToolURL(data.tool.name, version.version)} action>{version.version}</ListGroupItem>
	{/each}
</ListGroup>
