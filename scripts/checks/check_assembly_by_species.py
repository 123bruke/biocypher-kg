#!/usr/bin/env python3
"""
Verify genome assembly configurations across all species in BioCypher.

Ensures that:
1. Every species has the correct, verified genome assembly configured.
2. Non-human species (dmel, cel, mmu, rno) do NOT receive human assembly tags (GRCh38/hg38).
3. All configured assemblies exist in ALLOWED_ASSEMBLIES in helpers.py.
4. EPD adapter generates identifiers matching the verified assembly tag for each species.
5. Both production and sample configurations match.

Exits with code 0 on success, or code 1 if any assembly issue is found.
"""

import sys
import os
import argparse
from pathlib import Path
import yaml

# Expected verified assemblies per species
VERIFIED_SPECIES_ASSEMBLIES = {
    'hsa': 'GRCh38',
    'dmel': 'dm6',
    'cel': 'ce6',
    'mmu': 'mm10',
    'rno': 'rn6',
}

VERIFIED_SPECIES_TAXON_IDS = {
    'hsa': 9606,
    'dmel': 7227,
    'cel': 6239,
    'mmu': 10090,
    'rno': 10116,
}

HUMAN_ASSEMBLIES = {'GRCh38', 'hg38', 'GRCh37', 'hg19'}


def load_yaml_config(file_path: Path) -> dict:
    with open(file_path, 'r', encoding='utf-8') as f:
        # Ignore custom yaml tags if present (e.g. !include)
        class SafeLoaderIgnoreUnknown(yaml.SafeLoader):
            pass

        def unknown_constructor(loader, tag_suffix, node):
            return loader.construct_scalar(node)

        SafeLoaderIgnoreUnknown.add_multi_constructor('', unknown_constructor)
        return yaml.load(f, Loader=SafeLoaderIgnoreUnknown) or {}


def _load_allowed_assemblies(repo_root: Path, errors: list) -> list:
    """Read ALLOWED_ASSEMBLIES from helpers.py as source text (no BioCypher import)."""
    helpers_file = repo_root / "biocypher_metta" / "adapters" / "helpers.py"
    if not helpers_file.exists():
        errors.append(f"helpers.py not found at {helpers_file}")
        return []
    try:
        source = helpers_file.read_text(encoding="utf-8")
        # Very small, explicit parse to avoid importing helpers (which pulls biocypher/hgvs).
        import ast
        tree = ast.parse(source, filename=str(helpers_file))
        for node in tree.body:
            if isinstance(node, ast.Assign):
                for target in node.targets:
                    if isinstance(target, ast.Name) and target.id == "ALLOWED_ASSEMBLIES":
                        value = ast.literal_eval(node.value)
                        if not isinstance(value, (list, tuple)):
                            raise ValueError("ALLOWED_ASSEMBLIES must be a list/tuple")
                        return list(value)
        errors.append("ALLOWED_ASSEMBLIES not found in helpers.py")
    except Exception as e:
        errors.append(f"Failed to read ALLOWED_ASSEMBLIES from helpers.py: {e}")
    return []


def _check_id_generation(repo_root: Path, errors: list, checks_passed: list) -> None:
    """Verify build_regulatory_region_id behavior via isolated subprocess (no BioCypher init)."""
    import subprocess
    code = r'''
import importlib.util, pathlib, sys
helpers_path = pathlib.Path(sys.argv[1])
spec = importlib.util.spec_from_file_location("helpers_isolated", helpers_path)
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)
build_regulatory_region_id = mod.build_regulatory_region_id
for species, asm in [("hsa","GRCh38"),("dmel","dm6"),("cel","ce6"),("mmu","mm10"),("rno","rn6")]:
    if species == "hsa":
        d = build_regulatory_region_id("chr1", 1000000, 1000060)
        e = build_regulatory_region_id("chr1", 1000000, 1000060, assembly="GRCh38")
        assert d == "chr1_1000000_1000060_GRCh38"
        assert e == d
    else:
        got = build_regulatory_region_id("chr1", 1000000, 1000060, assembly=asm)
        assert got == f"chr1_1000000_1000060_{asm}"
try:
    build_regulatory_region_id("chr1", 1, 2, assembly="INVALID_ASM")
    raise SystemExit("NO_ERROR")
except ValueError:
    pass
print("OK")
'''
    env = os.environ.copy()
    # Prevent local .env/BioCypher init side effects as much as possible.
    env.setdefault("BIOCYPHER_SKIP_CONFIG", "1")
    helpers_path = repo_root / "biocypher_metta" / "adapters" / "helpers.py"
    result = subprocess.run(
        [sys.executable, "-c", code, str(helpers_path)],
        cwd=str(repo_root),
        capture_output=True,
        text=True,
        env=env,
    )
    if result.returncode == 0 and "OK" in result.stdout:
        checks_passed.append("id_generation")
        print("[OK] ID generation checks passed for hsa/dmel/cel/mmu/rno")
        print("[OK] Unsupported assembly correctly raises ValueError")
    else:
        out = (result.stdout or "") + (result.stderr or "")
        errors.append(f"ID generation check failed: {out.strip()[:500]}")


def check_assembly_configurations(repo_root: Path) -> bool:
    errors = []
    checks_passed = 0

    print("========================================================")
    print("  BioCypher Species Genome Assembly Verification")
    print(f"  Target Root: {repo_root.resolve()}")
    print("========================================================\n")

    # 1. Check ALLOWED_ASSEMBLIES in helpers.py (source parse, no project import side effects)
    allowed_assemblies = _load_allowed_assemblies(repo_root, errors)
    if allowed_assemblies:
        print(f"[OK] helpers.ALLOWED_ASSEMBLIES loaded: {allowed_assemblies}")
        checks_passed += 1

    for species, expected_assembly in VERIFIED_SPECIES_ASSEMBLIES.items():
        if expected_assembly not in allowed_assemblies:
            errors.append(
                f"Verified assembly '{expected_assembly}' for species '{species}' "
                f"is missing from ALLOWED_ASSEMBLIES ({allowed_assemblies})"
            )
        else:
            checks_passed += 1

    # 2. Check each species config and sample config
    config_dir = repo_root / "config"
    if not config_dir.exists():
        errors.append(f"Config directory not found: {config_dir}")
        for err in errors:
            print(f"[ERROR] {err}")
        return False

    for species, expected_assembly in VERIFIED_SPECIES_ASSEMBLIES.items():
        species_dir = config_dir / species
        if not species_dir.exists():
            errors.append(f"Missing supported species directory: {species_dir}")
            continue

        config_files = [
            species_dir / f"{species}_adapters_config.yaml",
            species_dir / f"{species}_adapters_config_sample.yaml",
        ]

        for cfg_file in config_files:
            if not cfg_file.exists():
                errors.append(f"Missing supported species config: {cfg_file}")
                continue

            rel_cfg = cfg_file.relative_to(repo_root)
            try:
                data = load_yaml_config(cfg_file)
            except Exception as e:
                errors.append(f"Failed to parse YAML {rel_cfg}: {e}")
                continue

            # Check epd entries
            for epd_key in ['epd_promoter', 'epd_promoter_regulates_gene']:
                if epd_key not in data:
                    errors.append(f"[{rel_cfg}] missing required EPD entry '{epd_key}'")
                    continue

                entry = data[epd_key]
                args = (entry.get('adapter') or {}).get('args') or {}
                configured_taxon_id = args.get('taxon_id')
                configured_assembly = args.get('assembly')

                # Every species' EPD config must identify the species explicitly.
                expected_taxon_id = VERIFIED_SPECIES_TAXON_IDS[species]
                if configured_taxon_id != expected_taxon_id:
                    errors.append(
                        f"[{rel_cfg}] {epd_key}: expected taxon_id {expected_taxon_id} "
                        f"for '{species}', but found {configured_taxon_id}."
                    )
                    continue

                # Non-human species MUST configure an assembly.
                if species != 'hsa':
                    if configured_assembly is None:
                        errors.append(
                            f"[{rel_cfg}] {epd_key}: missing 'assembly' argument. "
                            f"Non-human species '{species}' would fall back to default human GRCh38!"
                        )
                        continue

                    # Non-human species MUST NOT use human assembly.
                    if configured_assembly in HUMAN_ASSEMBLIES:
                        errors.append(
                            f"[{rel_cfg}] {epd_key}: invalid assembly '{configured_assembly}' for non-human species '{species}'. "
                            f"Non-human elements must NOT receive a human assembly tag!"
                        )
                        continue

                    # Check 3: Configured assembly must match verified assembly
                    if configured_assembly != expected_assembly:
                        errors.append(
                            f"[{rel_cfg}] {epd_key}: expected assembly '{expected_assembly}' for '{species}', "
                            f"but found '{configured_assembly}'."
                        )
                        continue

                else:
                    # For human, if configured, it must be GRCh38
                    if configured_assembly is not None and configured_assembly != 'GRCh38':
                        errors.append(
                            f"[{rel_cfg}] {epd_key}: human assembly should be GRCh38, found '{configured_assembly}'."
                        )
                        continue

                # Check 4: Configured assembly must be in ALLOWED_ASSEMBLIES
                if configured_assembly and configured_assembly not in allowed_assemblies:
                    errors.append(
                        f"[{rel_cfg}] {epd_key}: assembly '{configured_assembly}' is not in ALLOWED_ASSEMBLIES."
                    )
                    continue

                print(f"[OK] {rel_cfg} -> {epd_key}: assembly='{configured_assembly}'")
                checks_passed += 1

    # 3. Verify ID generation logic for all species (isolated subprocess).
    print("\nVerifying ID generation for each species:")
    before = len(errors)
    passed = []
    _check_id_generation(repo_root, errors, passed)
    if len(errors) == before:
        # count the representative checks (5 species + unsupported rejection)
        checks_passed += 6

    # 4. Scan shared adapter code for assembly-dependent ID builder usage.
    # This gives coverage/default-GRCh38 reliance visibility (issue #373).
    print("\nScanning adapter call sites for assembly-dependent ID builders:")
    try:
        scripts_dir = repo_root / "scripts" / "checks"
        if str(scripts_dir) not in sys.path:
            sys.path.insert(0, str(scripts_dir))
        from find_assembly_callers import scan_directory  # type: ignore

        calls = scan_directory(repo_root / "biocypher_metta")
        explicit = [c for c in calls if c["passes_assembly"]]
        relying_default = [c for c in calls if not c["passes_assembly"]]
        print(f"[OK] Found {len(calls)} call sites ({len(explicit)} explicit, {len(relying_default)} relying on default)")
        # EPD adapter must not rely on defaults.
        epd_defaults = [c for c in relying_default if c["file"].replace('\\','/').endswith("adapters/epd_adapter.py")]
        if epd_defaults:
            for c in epd_defaults:
                errors.append(
                    f"EPD adapter relies on default assembly at {c['file']}:{c['line']} ({c['func_called']})"
                )
        else:
            checks_passed += 1
    except Exception as e:
        errors.append(f"Failed to scan assembly builder call sites: {e}")

    print("\n--------------------------------------------------------")
    if errors:
        print(f"FAILED: {len(errors)} error(s) detected:")
        for err in errors:
            print(f"  [ERROR] {err}")
        print("--------------------------------------------------------\n")
        return False
    else:
        print(f"SUCCESS: All {checks_passed} assembly checks passed successfully.")
        print("--------------------------------------------------------\n")
        return True


def main():
    parser = argparse.ArgumentParser(
        description="Verify genome assembly configuration across BioCypher species."
    )
    parser.add_argument(
        'root_dir',
        nargs='?',
        default='.',
        help="Root directory of the repository (default: .)"
    )
    args = parser.parse_args()

    repo_root = Path(args.root_dir).resolve()
    success = check_assembly_configurations(repo_root)
    sys.exit(0 if success else 1)


if __name__ == '__main__':
    main()

