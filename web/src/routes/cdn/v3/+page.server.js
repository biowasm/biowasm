import { getStatsSummary } from "$lib/server/stats";

// Load download stats on the server so the table can be sorted by downloads on first render
export async function load({ platform }) {
	const summary = await getStatsSummary(platform);

	const downloads = {};
	const weekly = {};
	for(const tool in summary) {
		downloads[tool] = summary[tool].total;
		weekly[tool] = summary[tool].weekly.slice(-10);
	}

	return { downloads, weekly };
}
