import CONFIG from "@/biowasm.json";
import SIZES from "@/biowasm.sizes.json";

export function getToolURL(toolName, versionName, fileName) {
	let url = `${CONFIG.url}`;
	if(toolName)
		url += `/${toolName}`;
	if(versionName)
		url += `/${versionName}`;
	if(fileName)
		url += `/${fileName}`;
	return url;
}

// Byte size of a published file, recorded by bin/manifest.py at build time
export function getFileSize(toolName, versionName, fileName) {
	return SIZES[`${toolName}/${versionName}/${fileName}`] || null;
}

// 3610421 -> "3.6M"
export function formatCount(count) {
	return new Intl.NumberFormat("en", { notation: "compact", maximumFractionDigits: 1 }).format(count);
}

export function formatSize(bytes) {
	if(!bytes)
		return "";
	return bytes >= 1000 * 1000 ? `${(bytes / 1e6).toFixed(1)} MB` : `${Math.round(bytes / 1000)} KB`;
}

// Add `env: "stg"` to the Aioli config, whether or not the sample already passes options
export function withStgEnv(code) {
	const start = code.indexOf("new Aioli([");
	if(start === -1)
		return code;

	// The tools array holds no nested arrays, so the next "]" closes it
	const end = code.indexOf("]", start + "new Aioli([".length);
	if(end === -1)
		return code;

	const rest = code.slice(end + 1);
	const options = rest.match(/^\s*,\s*\{/);
	if(options)
		return code.slice(0, end + 1) + options[0] + ` env: "stg",` + rest.slice(options[0].length);
	return code.slice(0, end + 1) + `, { env: "stg" }` + rest;
}
