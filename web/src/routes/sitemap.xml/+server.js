import CONFIG from "@/biowasm.json";

// List every page so crawlers find the per-tool pages
export function GET({ url }) {
	const paths = ["/", "/documentation", CONFIG.url];
	for(const tool of CONFIG.tools.filter(t => t.listed !== false)) {
		paths.push(`${CONFIG.url}/${tool.name}`);
		for(const version of tool.versions)
			paths.push(`${CONFIG.url}/${tool.name}/${version.version}`);
	}

	const xml = `<?xml version="1.0" encoding="UTF-8"?>
<urlset xmlns="http://www.sitemaps.org/schemas/sitemap/0.9">
${paths.map(path => `<url><loc>${url.origin}${path}</loc></url>`).join("\n")}
</urlset>`;

	return new Response(xml, { headers: { "Content-Type": "application/xml" } });
}
