import { getStatsSummary, getTotalDownloads } from "$lib/server/stats";

// Downloads for the page header: every tool's on the packages list, else all of one tool's versions.
// Not per version: a new version's own count starts near zero, which looks like something is broken
export async function load({ params, platform }) {
	if(!params.tool)
		return { nbDownloads: await getTotalDownloads(platform) };

	return { nbDownloads: (await getStatsSummary(platform))[params.tool]?.total || 0 };
}
