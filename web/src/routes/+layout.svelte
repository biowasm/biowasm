<script>
import { browser } from "$app/environment";
import { page } from "$app/stores";
import { Styles, Container, Collapse, Navbar, NavbarToggler, NavbarBrand, Nav, NavItem, NavLink } from "@sveltestrap/sveltestrap";
import CONFIG from "@/biowasm.json";

let isOpen = browser && window.innerWidth >= 768;
$: path = $page.url.pathname.split("/")[1];
</script>

<svelte:head>
	<link rel="canonical" href="{$page.url.origin}{$page.url.pathname}" />
	<meta property="og:type" content="website" />
	<meta property="og:site_name" content="Biowasm" />
	<meta property="og:url" content="{$page.url.origin}{$page.url.pathname}" />
	<meta property="og:image" content="{$page.url.origin}/og.png" />
	<meta property="og:image:width" content="1200" />
	<meta property="og:image:height" content="630" />
	<meta name="twitter:card" content="summary_large_image" />
</svelte:head>

<!-- Bootstrap CSS and icons -->
<Styles />

<!-- Navbar -->
<Navbar color="light" expand="md" light container>
	<NavbarBrand href="/">
		<img alt="biowasm logo" height="40" src="/logo.png" />
		biowasm
	</NavbarBrand>
	<NavbarToggler on:click={() => isOpen = !isOpen} />
	<Collapse {isOpen} navbar expand="md" on:update={evt => isOpen = evt.detail}>
		<Nav class="ms-auto" navbar>
			<NavItem>
				<NavLink href="/" active={path === ""}>Home</NavLink>
			</NavItem>
			<NavItem>
				<NavLink href={CONFIG.url} active={path === "cdn"}>Packages</NavLink>
			</NavItem>
			<NavItem>
				<NavLink href="/documentation" active={path === "documentation"}>Documentation</NavLink>
			</NavItem>
			<NavItem>
				<NavLink href="https://github.com/biowasm/biowasm">GitHub</NavLink>
			</NavItem>
		</Nav>
	</Collapse>
</Navbar>

<!-- Page Content -->
<Container class="mt-4">
	<slot />
</Container>
