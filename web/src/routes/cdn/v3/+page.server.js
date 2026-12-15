import { getStatsSummary } from "$lib/server/stats";

// Load download stats on the server so the table can be sorted by downloads on first render
export async function load({ platform }) {
	const summary = await getStatsSummary(platform);

	const downloads = {};
	const weekly = {};
	for(const tool in summary) {
		downloads[tool] = summary[tool].total;
		const first = summary[tool].weekly.findIndex(count => count > 0);
		if(first !== -1)
			weekly[tool] = summary[tool].weekly.slice(Math.max(first, summary[tool].weekly.length - 10));
		// No complete week yet: all its downloads are from this week
		else if(summary[tool].total > 0)
			weekly[tool] = [summary[tool].total];
	}

	return { downloads, weekly };
}
