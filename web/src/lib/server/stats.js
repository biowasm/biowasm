import { dev } from "$app/environment";
import CONFIG from "@/biowasm.json";

// Download stats for the website, as summarized by the cron (see lib/cron.js). Format: {
//   tool: {
//     total: 123,
//     weekly: [12, 34, ...]  // last 52 complete weeks, oldest first
//   }
// }
// Server-only: nothing outside this site needs them
export async function getStatsSummary(platform) {
	// `platform` is defined even in `vite dev` (adapter-cloudflare emulates it), but with no KV
	// bindings, so the local path has to key off `dev` rather than off `platform`
	if(!dev)
		return (await platform.env.CDN.get("STATS_SUMMARY", { type: "json" })) || {};

	// Local dev: use downloaded counts (npx wrangler kv key get STATS_SUMMARY --binding CDN --env stg --remote --text > stats.local.json)
	const { readFile } = await import("node:fs/promises");
	const local = await readFile("stats.local.json", "utf8").then(JSON.parse).catch(() => null);
	if(local)
		return local;

	// Otherwise, return mock values for local development
	const summary = {};
	for(let tool of CONFIG.tools) {
		const weekly = Array.from({ length: 52 }, () => Math.round(700 * Math.random()));
		summary[tool.name] = { total: weekly.reduce((sum, count) => sum + count, 0), weekly };
	}
	return summary;
}

// Downloads across everything in the summary
export async function getTotalDownloads(platform) {
	const summary = await getStatsSummary(platform);
	return Object.values(summary).reduce((sum, tool) => sum + tool.total, 0);
}
