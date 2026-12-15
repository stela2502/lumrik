clean:
	@for path in */Cargo.toml; do \
		if [ -f "$$path" ]; then \
			dir=$$(dirname "$$path"); \
			echo "Cleaning in $$dir"; \
			(cd "$$dir" && cargo clean); \
		fi \
	done

RUST_WORKFLOW := .github/workflows/rust.yml

rust-setup:
	@echo "Scanning for Cargo.toml files..."
	@find ./ -maxdepth 2 -name Cargo.toml | while read cargo; do \
		dir=$$(dirname $$cargo); \
		repo_name=$$(basename $$dir); \
		readme="$$dir/README.md"; \
		workflow="$$dir/$(RUST_WORKFLOW)"; \
		\
		rust_badge="[![Rust](https://github.com/stela2502/$$repo_name/actions/workflows/rust.yml/badge.svg)](https://github.com/stela2502/$$repo_name/actions/workflows/rust.yml)"; \
		\
		if [ ! -f "$$readme" ]; then \
			echo "Creating $$readme"; \
			echo "$$rust_badge" > "$$readme"; \
		else \
			first_line=$$(head -n1 "$$readme"); \
			if [ "$$first_line" != "$$rust_badge" ]; then \
				echo "Fixing $$readme first line"; \
				tmp=$$(mktemp); \
				echo "$$rust_badge" > $$tmp; \
				cat "$$readme" >> $$tmp; \
				mv $$tmp "$$readme"; \
			fi \
		fi; \
		\
		if [ ! -f "$$workflow" ]; then \
			echo "Copying workflow to $$workflow"; \
			mkdir -p "$$(dirname $$workflow)"; \
			cp rust_cli.yml "$$workflow"; \
		fi; \
	done

.PHONY: install-musl-bins lumrik_tar_file

ROOT := $(HOME)/git_Projects


lumrik_tar_file:
	tar -czf lumrik-source.tar.gz \
		--exclude='*/target' \
		--exclude='*/target/*' \
		--exclude='*/out/*' \
		--exclude='*/.git' \
		--exclude='*.rej' \
		--exclude='*/.git/*' \
		--exclude='*.tar.gz' \
		--exclude='_STARtmp' \
		--exclude='_STARtmp/*' \
		--exclude='nelrune_test_out' \
		--exclude='nelrune_test_out/*' \
		--exclude='*.bam' \
		--exclude='*.bai' \
		--exclude='*.cram' \
		--exclude='*.fastq' \
		--exclude='*.fastq.gz' \
		--exclude='*.fq' \
		--exclude='*.fq.gz' \
		--exclude='*.sif' \
		--exclude='*.rds' \
		--exclude='*.h5' \
		--exclude='*.h5ad' \
		--exclude='*.mtx' \
		--exclude='*.mtx.gz' \
		--exclude='*/whitelists/*.txt.gz' \
		--exclude='*/star_index' \
		--exclude='*/.idea' \
		--exclude='*/.vscode' \
		--exclude='*.swp' \
		--exclude='sequences_many.txt' \
		lumrik
	@du -h lumrik-source.tar.gz


MUSL_TRIPLE := x86_64-unknown-linux-musl
MUSL_TARGET := target/$(MUSL_TRIPLE)/release
INDIGO_MOUNT := $(HOME)/indigo
INDIGO_BIN := $(HOME)/indigo_home/bin

.PHONY: install-binaries

install-binaries:
	@set -eu; \
	cd "$(PROJECT_DIR)"; \
	echo "Building $(PROJECT) native release binaries"; \
	artifacts=$$(mktemp); \
	trap 'rm -f "$$artifacts"' EXIT; \
	cargo build --release --workspace --bins --locked --message-format=json-render-diagnostics > "$$artifacts"; \
	mkdir -p "$(HOME)/bin"; \
	python3 -c 'import json,sys,pathlib,subprocess; dest=pathlib.Path(sys.argv[2]); paths=sorted({m["executable"] for m in map(json.loads,open(sys.argv[1])) if m.get("reason")=="compiler-artifact" and "bin" in m["target"]["kind"] and m.get("executable")}); assert paths,"No binaries built"; [(print("  installing",pathlib.Path(p).name,"->",dest,flush=True),subprocess.run(["install","-m","755",p,str(dest/pathlib.Path(p).name)],check=True)) for p in paths]' "$$artifacts" "$(HOME)/bin"

install-musl-bins:
	@mkdir -p "$(HOME)/bin"
	@echo "Building $(PROJECT) musl release binaries"
	@cd "$(PROJECT_DIR)" && \
		CMAKE_CROSSCOMPILING_EMULATOR=/usr/bin/env \
		cargo build -r --target $(MUSL_TRIPLE)
	@echo "Scanning $(PROJECT_DIR)/$(MUSL_TARGET)"
	@set -e; \
	dests="$(HOME)/bin"; \
	if mountpoint -q "$(INDIGO_MOUNT)" && [ -d "$(INDIGO_BIN)" ]; then \
		dests="$$dests $(INDIGO_BIN)"; \
		echo "Indigo mounted: remote deployment enabled"; \
	else \
		echo "WARNING: Indigo unavailable, installing locally only"; \
	fi; \
	find "$(PROJECT_DIR)/$(MUSL_TARGET)" \
		-maxdepth 1 \
		-type f \
		-executable \
		! -name "*.d" \
		-print | while read -r bin; do \
			name=$$(basename "$$bin"); \
			for dest in $$dests; do \
				target="$$dest/$$name"; \
				if [ ! -e "$$target" ] || ! cmp -s "$$bin" "$$target"; then \
					echo "  installing $$name -> $$dest"; \
					cp "$$bin" "$$target"; \
					chmod 755 "$$target"; \
				else \
					echo "  unchanged  $$name -> $$dest"; \
				fi; \
			done; \
		done

install-local:
	@echo "Installing musl binaries into /usr/local/bin"
	@find "$(ROOT)" -maxdepth 2 -name Cargo.toml -print | while read cargo; do \
		crate_dir=$$(dirname "$$cargo"); \
		release_dir="$$crate_dir/$(MUSL_TARGET)"; \
		if [ ! -d "$$release_dir" ]; then \
			continue; \
		fi; \
		echo "Scanning $$crate_dir"; \
		find "$$release_dir" -maxdepth 1 -type f -executable ! -name "*.d" -print | while read bin; do \
			name=$$(basename "$$bin"); \
			target="/usr/local/bin/$$name"; \
			if [ ! -e "$$target" ] || ! cmp -s "$$bin" "$$target"; then \
				echo "  installing $$name -> /usr/local/bin"; \
				sudo install -m 755 "$$bin" "$$target"; \
			else \
				echo "  unchanged  $$name -> /usr/local/bin"; \
			fi; \
		done; \
	done

# Resolve the project from the caller's directory (make -C ../ ...).
PROJECT_DIR = $(abspath $(CURDIR)/$(PROJECT))
LUMRIK_IMAGE := ghcr.io/stela2502/lumrik
SINGULARITY_LOCAL ?= $(HOME)/containers
NF_TEST ?= nf-test

.PHONY: rust-release rust-install lumrik-release-image lumrik-image norn-release

# Version changes are independent of release publication.
.PHONY: bump-patch bump-minor bump-major bump-version
bump-patch bump-minor bump-major: bump-%:
	@$(MAKE) bump-version PROJECT="$(PROJECT)" BUMP_LEVEL=$* VERSION=

bump-version:
	@set -eu; \
	cd "$(PROJECT_DIR)"; \
	old_version=$$(python3 -c 'import tomllib; d=tomllib.load(open("Cargo.toml","rb")); print(d.get("workspace",{}).get("package",{}).get("version") or d.get("package",{}).get("version") or "")'); \
	version="$(VERSION)"; \
	if [ -n "$(BUMP_LEVEL)" ]; then \
		version=$$(python3 -c 'import sys,re; v=sys.argv[1]; assert re.fullmatch(r"(0|[1-9][0-9]*)\.(0|[1-9][0-9]*)\.(0|[1-9][0-9]*)",v), "Expected stable X.Y.Z"; a,b,c=map(int,v.split(".")); print("%d.%d.%d" % {"major":(a+1,0,0),"minor":(a,b+1,0),"patch":(a,b,c+1)}[sys.argv[2]])' "$$old_version" "$(BUMP_LEVEL)"); \
	fi; \
	printf '%s\n' "$$version" | grep -Eq '^(0|[1-9][0-9]*)\.(0|[1-9][0-9]*)\.(0|[1-9][0-9]*)$$' || { echo 'Specify VERSION=X.Y.Z'; exit 1; }; \
	[ -n "$$old_version" ] || { echo 'No root Cargo version'; exit 1; }; \
	if [ "$$old_version" = "$$version" ]; then echo "Already $$version"; exit 0; fi; \
	python3 -c 'import pathlib,re,sys,tomllib; p=pathlib.Path("Cargo.toml"); s=p.read_text(); d=tomllib.loads(s); section="workspace.package" if d.get("workspace",{}).get("package",{}).get("version") else "package"; pattern=r"(?m)^\["+re.escape(section)+r"\][^\n]*\n(?:(?!^\[)[\s\S])*?^([ \t]*version[ \t]*=[ \t]*)([\"\x27])[^\n]*?\2"; out,n=re.subn(pattern,lambda m:m.group(0)[:m.start(2)-m.start(0)]+m.group(2)+sys.argv[1]+m.group(2),s,count=1); assert n==1; tomllib.loads(out); p.write_text(out)' "$$version"; \
	cargo update --workspace; \
	echo "Version $$old_version -> $$version (not committed)"

# Release the version already present in Cargo.toml.
rust-release:
	@set -eu; \
	[ -z "$(VERSION)" ] || { echo "Use bump-version VERSION=... before rust-release"; exit 1; }; \
	cd "$(PROJECT_DIR)"; \
	version=$$(python3 -c 'import tomllib; d=tomllib.load(open("Cargo.toml","rb")); print(d.get("workspace",{}).get("package",{}).get("version") or d.get("package",{}).get("version") or "")'); \
	printf '%s\n' "$$version" | grep -Eq '^(0|[1-9][0-9]*)\.(0|[1-9][0-9]*)\.(0|[1-9][0-9]*)$$' || { echo 'Expected a stable Cargo version X.Y.Z'; exit 1; }; \
	test -f Cargo.toml; \
	test "$$(git rev-parse --show-toplevel)" = "$$(pwd -P)"; \
	branch=$$(git symbolic-ref --short HEAD); \
	tag="v$$version"; \
	printf '\n=== Rust release: %s ===\nVersion: %s\nGit tag: %s\nBranch: %s\n\n' "$(PROJECT)" "$$version" "$$tag" "$$branch"; \
	remote=$$(git ls-remote --tags origin "refs/tags/$$tag" "refs/tags/$$tag^{}"); \
	if [ -n "$$remote" ]; then \
		remote_commit=$$(printf '%s\n' "$$remote" | awk 'END{print $$1}'); \
		[ "$$remote_commit" = "$$(git rev-parse HEAD)" ] && [ -z "$$(git status --porcelain)" ] || { echo 'ERROR: published tag differs from clean HEAD'; exit 1; }; \
	fi; \
	if [ -n "$$(git status --porcelain)" ]; then \
		git status --short; printf 'Commit all changes for release? [y/N] '; read answer; \
		case "$$answer" in y|Y|yes|YES) git add -A; git commit ;; *) exit 1 ;; esac; \
	fi; \
	printf '%s: %s\n' 'Building release' "$$tag"; \
	cargo build --release --workspace; \
	printf '%s: %s\n' 'Testing release' "$$tag"; \
	cargo test --release --workspace; \
	if [ "$(RELEASE_MUSL)" = 1 ]; then CMAKE_CROSSCOMPILING_EMULATOR=/usr/bin/env cargo build --release --workspace --target "$(MUSL_TRIPLE)"; fi; \
	[ -z "$$(git status --porcelain)" ] || { echo 'Build changed files; review and retry'; exit 1; }; \
	[ -z "$$(git status --porcelain)" ] || { echo 'Release tree is dirty'; exit 1; }; \
	if git rev-parse -q --verify "refs/tags/$$tag" >/dev/null; then \
		if [ "$$(git rev-list -n1 "$$tag")" != "$$(git rev-parse HEAD)" ]; then \
			[ -z "$$remote" ] || exit 1; \
			printf 'Move unpublished tag %s to HEAD? [y/N] ' "$$tag"; read answer; \
			case "$$answer" in y|Y|yes|YES) git tag -f "$$tag" ;; *) exit 1 ;; esac; \
		fi; \
	else git tag "$$tag"; fi; \
	printf '%s: %s\n' 'Publishing release' "$$tag"; \
	git push --atomic origin "HEAD:refs/heads/$$branch" "refs/tags/$$tag"; \
	echo "Published $$tag"

rust-install:
	@cd "$(PROJECT_DIR)" && cargo install --path . --root "$(HOME)" --locked

# Lumrik retains its own container workflow, but uses the generic release.
lumrik-release-image:
	@$(MAKE) rust-release PROJECT=lumrik RELEASE_MUSL=1
	@$(MAKE) lumrik-image

# Resume/download an already published image without rebuilding Rust.
lumrik-image:
	@set -eu; \
	version="$(VERSION)"; \
	if [ -z "$$version" ]; then version=$$(cd "$(CURDIR)/lumrik" && python3 -c 'import tomllib; d=tomllib.load(open("Cargo.toml","rb")); print(d.get("workspace",{}).get("package",{}).get("version") or d.get("package",{}).get("version") or "")'); fi; \
	printf '%s\n' "$$version" | grep -Eq '^[0-9]+\.[0-9]+\.[0-9]+$$' || { echo 'Specify VERSION=X.Y.Z'; exit 1; }; \
	tag="v$$version"; \
	printf '\n=== Lumrik container ===\nGit tag: %s\nContainer: %s:%s\n\n' "$$tag" "$(LUMRIK_IMAGE)" "$$tag"; \
	cd "$(CURDIR)/lumrik"; \
	git ls-remote --exit-code --tags origin "refs/tags/$$tag" >/dev/null; \
	for attempt in $$(seq 1 60); do \
		run_id=$$(gh run list --repo stela2502/lumrik --workflow 'Publish Lumrik runtime container' --branch "$$tag" --limit 1 --json databaseId --jq '.[0].databaseId // empty'); \
		[ -z "$$run_id" ] || break; sleep 3; \
	done; \
	[ -n "$$run_id" ] || { echo 'No container workflow found; retry lumrik-image later'; exit 1; }; \
	echo "Waiting for container workflow $$run_id ($$tag)"; \
	gh run watch "$$run_id" --repo stela2502/lumrik --exit-status; \
	mkdir -p "$(SINGULARITY_LOCAL)"; \
	sif="$(SINGULARITY_LOCAL)/ghcr.io-stela2502-lumrik-$$tag.img"; \
	echo "Downloading container $$tag to $$sif"; \
	apptainer pull --force "$$sif" "docker://$(LUMRIK_IMAGE):$$tag"

# VERSION optionally overrides the neighbouring Lumrik version.
norn-release:
	@set -eu; \
	cd "$(CURDIR)/norn"; \
	version="$(VERSION)"; \
	if [ -z "$$version" ]; then version=$$(cd "$(CURDIR)/lumrik" && python3 -c 'import tomllib; d=tomllib.load(open("Cargo.toml","rb")); print(d.get("workspace",{}).get("package",{}).get("version") or d.get("package",{}).get("version") or "")'); fi; \
	printf '%s\n' "$$version" | grep -Eq '^[0-9]+\.[0-9]+\.[0-9]+$$' || { echo 'Specify VERSION=X.Y.Z'; exit 1; }; \
	branch=$$(git symbolic-ref --short HEAD); \
	tag="v$$version"; \
	printf '\n=== Norn release ===\nLumrik version: %s\nNorn tag: %s\nContainer: %s:%s\nBranch: %s\n\n' "$$version" "$$tag" "$(LUMRIK_IMAGE)" "$$tag" "$$branch"; \
	git fetch origin --tags; \
	if git show-ref --verify --quiet "refs/tags/$$tag"; then echo "Norn tag $$tag already exists; refusing to move it"; exit 1; fi; \
	[ -z "$$(git status --porcelain)" ] || { echo 'Commit existing Norn changes first'; git status --short; exit 1; }; \
	python3 -c 'import pathlib,re,sys; p=pathlib.Path("nextflow.config"); s=p.read_text(); out,n=re.subn(r"ghcr\.io/stela2502/lumrik:v[0-9]+\.[0-9]+\.[0-9]+", "ghcr.io/stela2502/lumrik:v"+sys.argv[1],s); assert n==1,"Expected exactly one Lumrik image reference"; p.write_text(out)' "$$version"; \
	printf '%s: %s\n' '[1/5] Running regression tests' "$$tag"; \
	$(NF_TEST) test; \
	printf '%s: %s\n' '[2/5] Committing container update if needed' "$$tag"; \
	if ! git diff --quiet -- nextflow.config; then git add nextflow.config; git commit -m "Use Lumrik v$$version"; fi; \
	[ -z "$$(git status --porcelain)" ] || { echo 'Norn tree is dirty after tests'; exit 1; }; \
	printf '%s: %s\n' '[3/5] Creating release tag' "$$tag"; \
	git tag -a "$$tag" -m "Norn release $$tag (Lumrik v$$version)"; \
	printf '%s: %s\n' '[4/5] Pushing branch and tag' "$$tag"; \
	git push --atomic origin "HEAD:refs/heads/$$branch" "refs/tags/$$tag"; \
	echo "[5/5] Published Norn $$tag"

.PHONY: norn_tar_file

norn_tar_file:
	tar -czf norn-source.tar.gz \
		--exclude='target' \
		--exclude='.git' \
		--exclude='*.bam' \
		--exclude='*.bai' \
		--exclude='*.cram' \
		--exclude='*.fastq' \
		--exclude='*.fastq.gz' \
		--exclude='*.fq' \
		--exclude='*.fq.gz' \
		--exclude='*.sif' \
		--exclude='*.rds' \
                --exclude='*.rej' \
		--exclude='*.h5' \
		--exclude='*.h5ad' \
		--exclude='*.mtx' \
		--exclude='*.mtx.gz' \
		--exclude='*/whitelists/*.txt.gz' \
		--exclude='*/star_index' \
		--exclude='*/.idea' \
		--exclude='*/.vscode' \
		--exclude='*.swp' \
	        --exclude='work' \
                --exclude='.nextflow' \
                --exclude='.nextflow.log*' \
                --exclude='results' \
                --exclude='*.mmi' \
                --exclude='*.img' \
		norn
	@du -h norn-source.tar.gz



PROJECT ?= $(notdir $(PWD))
TARFILE = $(PROJECT)-source.tar.gz

source_tar:
	@test -d "$(PROJECT)" || { echo "ERROR: $(PROJECT) does not exist"; exit 1; }
	tar -czf "$(TARFILE)" \
		--exclude='$(PROJECT)/target' \
		--exclude='$(PROJECT)/.git' \
		--exclude='*.bam' \
		--exclude='*.bai' \
		--exclude='*.cram' \
		--exclude='*.fastq' \
		--exclude='*.fastq.gz' \
		--exclude='*.fq' \
		--exclude='*.fq.gz' \
		--exclude='*.sif' \
		--exclude='*.rds' \
		--exclude='*.h5' \
                --exclude='*.rej' \
		--exclude='*.h5ad' \
		--exclude='*.mtx' \
		--exclude='*.mtx.gz' \
		--exclude='*/whitelists/*.txt.gz' \
		--exclude='*/star_index' \
		--exclude='*/.idea' \
		--exclude='*/.vscode' \
		--exclude='*.swp' \
		"$(PROJECT)"
	@du -h "$(TARFILE)"

