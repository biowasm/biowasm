// Cron that gathers stats from all Durable Objects and stores a summary in a KV
// for fast access. Note that BIOWASM_CONFIG is defined in `bin/postbuild.sh`.
entry_default.scheduled = async (event, env, ctx) => {
	ctx.waitUntil(cron(env));
};

// Cron logic
async function cron(env) {
	console.log("Starting cron on env =", env.ENVIRONMENT);

	// Loop through each tool
	const stats = {};
	const latestVersion = {};  // { "seqtk": "1.3", "samtools": "1.10" }
	for(let tool of BIOWASM_CONFIG.tools) {
		stats[tool.name] = {};
		latestVersion[tool.name] = tool.versions.at(-1).version;

		// Loop through each version
		for(let version of tool.versions) {
			stats[tool.name][version.version] = {};

			// Loop through each program: downloads in the browser are counted on its .js file, and
			// downloads for the command line on its .wasi.wasm file, which -simd programs don't have
			for(let file of tool.programs.flatMap(p => p.endsWith("-simd") ? [`${p}.js`] : [`${p}.js`, `${p}.wasi.wasm`])) {
				// Get Durable Object
				const path = `${tool.name}/${version.version}/${file}`;
				const id = env.stats.idFromName(path);
				const obj = env.stats.get(id);

				// Send HTTP request to Durable Object
				const statsPrgm = await (await obj.fetch(`https://biowasm-v3-${env.ENVIRONMENT}.robert.workers.dev`)).json();
				for(let date in statsPrgm) {
					if(!(date in stats[tool.name][version.version]))
						stats[tool.name][version.version][date] = 0;
					stats[tool.name][version.version][date] += statsPrgm[date];
				}
			}
		}
	}
	// Special case for Aioli: assign CDN v2 stats to 2.x.x versions
	latestVersion["aioli"] = "2.x.x";

	// Bring in stats from v2 CDN
	const statsOld = await env.CDN_V2.get("summary", { type: "json" });
	for(let date in statsOld) {
		for(let toolName in statsOld[date]) {
			// CDN v2 didn't store stats per version so we use latest version
			const versionName = latestVersion[toolName];
			if(!(toolName in stats))
				stats[toolName] = {};
			if(!(versionName in stats[toolName]))
				stats[toolName][versionName] = {};
			if(!(date in stats[toolName][versionName]))
				stats[toolName][versionName][date] = 0
			stats[toolName][versionName][date] += statsOld[date][toolName];
		}
	}

	// Set totals
	for(let toolName in stats) {
		for(let versionName in stats[toolName]) {
			let total = 0;
			for(let date in stats[toolName][versionName])
				if(date !== "total")
					total += stats[toolName][versionName][date];
			stats[toolName][versionName]["total"] = total;
		}
	}

	// Save in KV store
	await env.CDN.put("STATS", JSON.stringify(stats));
	// The website reads this instead: STATS holds every day since the start, so parsing it on
	// each page view gets slower with every tool and every year
	await env.CDN.put("STATS_SUMMARY", JSON.stringify(summarizeStats(stats)));

	console.log("Done cron on env =", env.ENVIRONMENT);
}

// Per tool: all-time downloads, and downloads in each of the last 52 complete weeks, oldest first.
// The current week is left out since its partial count would look like a drop
function summarizeStats(stats) {
	const NB_WEEKS = 52;
	const MS_PER_DAY = 24 * 60 * 60 * 1000;

	// Map each day of those weeks to its week, so the loop below is a lookup rather than date parsing
	const today = new Date();
	const monday = Date.UTC(today.getUTCFullYear(), today.getUTCMonth(), today.getUTCDate()) - ((today.getUTCDay() + 6) % 7) * MS_PER_DAY;
	const dayToWeek = {};
	for(let day = 0; day < NB_WEEKS * 7; day++)
		dayToWeek[new Date(monday - (NB_WEEKS * 7 - day) * MS_PER_DAY).toISOString().slice(0, 10)] = Math.floor(day / 7);

	const summary = {};
	for(const tool in stats) {
		summary[tool] = { total: 0, weekly: new Array(NB_WEEKS).fill(0) };
		for(const version in stats[tool]) {
			summary[tool].total += stats[tool][version].total || 0;
			for(const date in stats[tool][version]) {
				const week = dayToWeek[date];
				if(week !== undefined)
					summary[tool].weekly[week] += stats[tool][version][date];
			}
		}
	}
	return summary;
}
