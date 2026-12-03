import { getTotalDownloads } from "$lib/server/stats";

// Downloads across all tools, shown in the hero
export async function load({ platform }) {
	return { nbDownloads: await getTotalDownloads(platform) };
}
