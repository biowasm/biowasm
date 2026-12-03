import { getStatsSummary } from "$lib/server/stats";

// Downloads across all of a tool's versions, for the badge next to its name. Not per version:
// a new version's own count starts near zero, which looks like something is broken
export async function load({ params, platform }) {
	if(!params.tool)
		return { nbDownloads: null };

	return { nbDownloads: (await getStatsSummary(platform))[params.tool]?.total || 0 };
}
