use std::{collections::{BTreeMap, BTreeSet}, env, fs, path::{Path, PathBuf}};
use quote::ToTokens;
use syn::{spanned::Spanned, visit::{self, Visit}, *};

#[derive(Default)]
struct Audit {
    structs: Vec<Record>,
    functions: Vec<(String, String, Vec<String>)>,
    methods: BTreeMap<String, usize>,
    meaningful_methods: BTreeMap<String, usize>,
    test_references: BTreeMap<String, usize>,
    structural: Vec<StructuralMetric>,
    consumers: BTreeMap<String, BTreeSet<String>>,
    test_consumers: BTreeMap<String, BTreeSet<String>>,
    references: BTreeMap<String, usize>,
    trait_impls: BTreeSet<String>,
    reference_files: usize,
    reference_failures: usize,
    findings: BTreeSet<(String, String, String)>,
    location: String,
    depth: usize,
    files: usize,
    lines: usize,
    failures: usize,
    library_files: BTreeSet<PathBuf>,
    library_free_functions: usize,
    in_library: bool,
}
struct Record { derives: BTreeSet<String>, name: String, location: String, fields: usize, inner: Option<String>, children: BTreeSet<String> }

// Rank the worst supported path, not merely the longest path.
#[derive(Debug, Clone)]
struct StructuralMetric {
    location: String,
    path: Vec<String>,
    implemented: usize,
    methods: usize,
    test_refs: usize,
}
impl StructuralMetric {
    fn ratio(&self) -> f64 {
        self.path.len() as f64 / self.implemented.max(1) as f64
    }
}
impl Record {
    fn render_consumers(&self, audit: &Audit, out: &mut String) {
        use std::fmt::Write;
        let _ = writeln!(out, "\n  {} | {}", self.name, self.location);
        for (label, sites) in [("External", &audit.consumers), ("Test", &audit.test_consumers)] {
            let entries = sites.get(&self.name);
            let _ = writeln!(out, "    {label} consumers (syntactic): {}", entries.map_or(0, BTreeSet::len));
            if let Some(entries) = entries {
                for site in entries { let _ = writeln!(out, "      {site}"); }
            }
        }
    }

    fn render_tree(&self, audit: &Audit, records: &BTreeMap<String, &Record>,
        active: &mut BTreeSet<String>, shown: &mut BTreeSet<String>, prefix: &str, branch: &str, out: &mut String) {
        use std::fmt::Write;
        let count = audit.meaningful_methods.get(&self.name).copied().unwrap_or(0);
        let tests = audit.test_references.get(&self.name).copied().unwrap_or(0);
        if !active.insert(self.name.clone()) {
            let _ = writeln!(out, "{prefix}{branch}{} (cycle)", self.name);
            return;
        }
        let _ = writeln!(out, "{prefix}{branch}{} | meaningful methods: {count} | test refs: {tests} | {}", self.name, self.location);
        let consumers = audit.consumers.get(&self.name).map_or(0, BTreeSet::len);
        let test_consumers = audit.test_consumers.get(&self.name).map_or(0, BTreeSet::len);
        let _ = writeln!(out, "{prefix}    external consumers (syntactic): {consumers} | test consumers: {test_consumers} | derives: {}",
            self.derives.iter().cloned().collect::<Vec<_>>().join(", "));
        shown.insert(self.name.clone());
        let next = format!("{prefix}{}", match branch { "├── " => "│   ", "└── " => "    ", _ => "" });
        let children: Vec<_> = self.children.iter().filter_map(|name| records.get(name)).collect();
        for (i, child) in children.iter().enumerate() {
            child.render_tree(audit, records, active, shown, &next, if i + 1 == children.len() { "└── " } else { "├── " }, out);
        }
        active.remove(&self.name);
    }

    fn worst_path(&self, records: &BTreeMap<String, &Record>, audit: &Audit,
        active: &mut BTreeSet<String>, path: &mut Vec<String>, implemented: usize,
        methods: usize, test_refs: usize, best: &mut Option<StructuralMetric>) {
        if !active.insert(self.name.clone()) { return; }
        path.push(self.name.clone());
        let count = audit.meaningful_methods.get(&self.name).copied().unwrap_or(0);
        let implemented = implemented + usize::from(count > 0);
        let methods = methods + count;
        let test_refs = test_refs + audit.test_references.get(&self.name).copied().unwrap_or(0);
        if path.len() >= 2 && !self.children.iter().any(|child| records.contains_key(child) && !active.contains(child)) {
            let candidate = StructuralMetric { location: String::new(), path: path.clone(), implemented, methods, test_refs };
            if best.as_ref().is_none_or(|old| candidate.ratio().total_cmp(&old.ratio())
                .then_with(|| candidate.path.len().cmp(&old.path.len())).is_gt()) {
                *best = Some(candidate);
            }
        }
        for child in &self.children {
            if let Some(record) = records.get(child) {
                record.worst_path(records, audit, active, path, implemented, methods, test_refs, best);
            }
        }
        path.pop();
        active.remove(&self.name);
    }
}

// A deliberately conservative syntax heuristic, not semantic analysis.
fn meaningful(block: &Block) -> bool {
    match block.stmts.as_slice() {
        [] => false,
        [Stmt::Expr(expr, _)] => !matches!(expr,
            Expr::Field(_) | Expr::Path(_) | Expr::Lit(_) | Expr::Reference(_) |
            Expr::Struct(_) | Expr::MethodCall(_) | Expr::Call(_) | Expr::Tuple(_)),
        _ => true,
    }
}

#[derive(Default)]
struct FieldTypes(BTreeSet<String>);
impl<'ast> Visit<'ast> for FieldTypes {
    fn visit_type_path(&mut self, node: &'ast TypePath) {
        if let Some(segment) = node.path.segments.last() {
            self.0.insert(segment.ident.to_string());
        }
        visit::visit_type_path(self, node);
    }
}

fn ordinary_accessor(name: &str, call: &ExprMethodCall) -> bool {
    // Same-name delegation of standard queries is an interface, not a processor.
    let target = call.method.to_string();
    let query = matches!(target.as_str(), "len" | "is_empty" | "get" | "contains" | "contains_key" | "iter" | "keys" | "values" | "as_ref" | "as_slice" | "count" | "size");
    query || (call.args.is_empty() && name == target && !matches!(target.as_str(), "run" | "execute" | "process" | "finish" | "flush" | "merge" | "join" | "start" | "stop" | "reset" | "clear" | "build" | "write" | "read" | "update" | "submit"))
}

fn type_name(ty: &Type) -> Option<String> {
    match ty {
        Type::Reference(r) => type_name(&r.elem),
        Type::Path(p) => p.path.segments.last().map(|s| s.ident.to_string()),
        _ => None,
    }
}

#[derive(Default)]
struct ReferenceScan {
    counts: BTreeMap<String, usize>,
    test_counts: BTreeMap<String, usize>,
    in_test: bool,
    location: String,
    owner: Option<String>,
    consumers: BTreeMap<String, BTreeSet<String>>,
    test_consumers: BTreeMap<String, BTreeSet<String>>,
}
impl ReferenceScan {
    fn collect_consumer(&mut self, sig: &Signature, block: &Block) {
        let mut types = ConsumerPaths::default();
        types.visit_signature(sig);
        types.visit_block(block);
        let function = match &self.owner {
            Some(owner) => format!("{owner}::{}", sig.ident),
            None => sig.ident.to_string(),
        };
        let id = format!("{}:{}:{}  {function}", self.location, sig.ident.span().start().line, sig.ident.span().start().column + 1);
        let target = if self.in_test { &mut self.test_consumers } else { &mut self.consumers };
        for name in types.0 {
            if self.owner.as_ref() != Some(&name) {
                target.entry(name).or_default().insert(id.clone());
            }
        }
    }
}
impl<'ast> Visit<'ast> for ConsumerPaths {
    fn visit_path(&mut self, node: &'ast syn::Path) {
        for segment in &node.segments { self.0.insert(segment.ident.to_string()); }
        visit::visit_path(self, node);
    }
}
#[derive(Default)]
struct ConsumerPaths(BTreeSet<String>);
impl<'ast> Visit<'ast> for ReferenceScan {
    fn visit_item_mod(&mut self, node: &'ast ItemMod) {
        let previous = self.in_test;
        self.in_test |= Audit::test_only(&node.attrs);
        visit::visit_item_mod(self, node);
        self.in_test = previous;
    }
    fn visit_item_fn(&mut self, node: &'ast ItemFn) {
        let previous = self.in_test;
        self.in_test |= Audit::test_only(&node.attrs);
        self.collect_consumer(&node.sig, &node.block);
        visit::visit_item_fn(self, node);
        self.in_test = previous;
    }
    fn visit_item_impl(&mut self, node: &'ast ItemImpl) {
        let previous = self.owner.take();
        self.owner = type_name(&node.self_ty).or_else(|| node.trait_.as_ref().and_then(|(_, path, _)| path.segments.last().map(|segment| segment.ident.to_string())));
        let was_test = self.in_test;
        self.in_test |= Audit::test_only(&node.attrs);
        visit::visit_item_impl(self, node);
        self.in_test = was_test;
        self.owner = previous;
    }
    fn visit_impl_item_fn(&mut self, node: &'ast ImplItemFn) {
        let previous = self.in_test;
        self.in_test |= Audit::test_only(&node.attrs);
        self.collect_consumer(&node.sig, &node.block);
        visit::visit_impl_item_fn(self, node);
        self.in_test = previous;
    }
    fn visit_path(&mut self, node: &'ast syn::Path) {
        for segment in &node.segments {
            *self.counts.entry(segment.ident.to_string()).or_default() += 1;
            if self.in_test { *self.test_counts.entry(segment.ident.to_string()).or_default() += 1; }
        }
        visit::visit_path(self, node);
    }
}

impl Audit {
    fn scan_references(&mut self, root: &Path) -> std::io::Result<()> {
        for entry in fs::read_dir(root)? {
            let entry = entry?;
            let path = entry.path();
            let kind = entry.file_type()?;
            if kind.is_dir() {
                if !matches!(entry.file_name().to_str(), Some("target" | ".git" | "vendor" | "lumrik-audit" | "rust-htslib")) {
                    self.scan_references(&path)?;
                }
            } else if kind.is_file() && path.extension().is_some_and(|x| x == "rs") {
                self.reference_files += 1;
                match syn::parse_file(&fs::read_to_string(&path)?) {
                    Ok(file) => {
                        let mut scan = ReferenceScan::default();
                        scan.location = path.display().to_string();
                        scan.in_test = path.components().any(|c| c.as_os_str() == "tests");
                        scan.visit_file(&file);
                        for (name, sites) in scan.consumers { self.consumers.entry(name).or_default().extend(sites); }
                        for (name, sites) in scan.test_consumers { self.test_consumers.entry(name).or_default().extend(sites); }
                        for (name, count) in scan.test_counts {
                            *self.test_references.entry(name).or_default() += count;
                        }
                        for (name, count) in scan.counts {
                            *self.references.entry(name).or_default() += count;
                        }
                    }
                    Err(e) => { self.reference_failures += 1; eprintln!("reference scan {}: {e}", path.display()); }
                }
            }
        }
        Ok(())
    }

    fn at(&self, span: proc_macro2::Span) -> String {
        format!("{}:{}", self.location, span.start().line)
    }
    fn flag(&mut self, kind: &str, location: String, detail: String) {
        self.findings.insert((kind.into(), location, detail));
    }
    fn test_only(attrs: &[Attribute]) -> bool {
        attrs.iter().any(|a| a.path().is_ident("test") ||
            (a.path().is_ident("cfg") && a.parse_args::<syn::Path>().is_ok_and(|p| p.is_ident("test"))))
    }
    fn library_modules(&mut self, file: &Path, module_dir: &Path) -> std::io::Result<()> {
        let file = file.canonicalize()?;
        if !self.library_files.insert(file.clone()) { return Ok(()); }
        let source = fs::read_to_string(&file)?;
        if let Ok(parsed) = syn::parse_file(&source) {
            self.library_items(&parsed.items, file.parent().unwrap_or(module_dir), module_dir)?;
        }
        Ok(())
    }
    fn library_items(&mut self, items: &[Item], file_dir: &Path, module_dir: &Path) -> std::io::Result<()> {
        for item in items {
            match item {
                Item::Mod(m) if !Self::test_only(&m.attrs) => {
                    let name = m.ident.to_string();
                    if let Some((_, items)) = &m.content {
                        self.library_items(items, file_dir, &module_dir.join(&name))?;
                    } else {
                        let explicit = m.attrs.iter().find_map(|a| {
                            if !a.path().is_ident("path") { return None; }
                            if let Meta::NameValue(v) = &a.meta {
                                if let Expr::Lit(e) = &v.value {
                                    if let Lit::Str(s) = &e.lit { return Some(file_dir.join(s.value())); }
                                }
                            }
                            None
                        });
                        let flat = module_dir.join(format!("{name}.rs"));
                        let nested = module_dir.join(&name).join("mod.rs");
                        let path = explicit.clone().unwrap_or_else(|| if flat.is_file() { flat } else { nested });
                        if path.is_file() {
                            let child_dir = if explicit.is_some() || path.file_name().is_some_and(|n| n == "mod.rs") {
                                path.parent().unwrap().to_path_buf()
                            } else { module_dir.join(&name) };
                            self.library_modules(&path, &child_dir)?;
                        }
                    }
                }
                Item::Macro(m) if m.mac.path.is_ident("include") && !Self::test_only(&m.attrs) => {
                    if let Ok(path) = syn::parse2::<LitStr>(m.mac.tokens.clone()) {
                        let path = file_dir.join(path.value());
                        if path.is_file() { self.library_modules(&path, module_dir)?; }
                    }
                }
                _ => {}
            }
        }
        Ok(())
    }
    fn scan(&mut self, root: &Path) -> std::io::Result<()> {
        let mut entries = fs::read_dir(root)?.collect::<std::io::Result<Vec<_>>>()?;
        entries.sort_by_key(|e| e.path());
        for entry in entries {
            let path = entry.path();
            let kind = entry.file_type()?;
            if kind.is_dir() {
                if !matches!(entry.file_name().to_str(), Some("target" | ".git" | "vendor" | "tests" | "examples" | "benches" | "lumrik-audit" | "rust-htslib")) {
                    self.scan(&path)?;
                }
            } else if kind.is_file() && path.extension().is_some_and(|x| x == "rs") {
                self.location = path.display().to_string();
                self.in_library = self.library_files.contains(&path.canonicalize()?);
                let source = fs::read_to_string(&path)?;
                self.files += 1;
                self.lines += source.lines().count();
                match syn::parse_file(&source) {
                    Ok(file) => self.visit_file(&file),
                    Err(e) => { self.failures += 1; eprintln!("{}: {e}", path.display()); }
                }
            }
        }
        Ok(())
    }
    fn check_duplicate_signatures(&mut self, node: &ItemImpl) {
        // Compare inherent methods only: trait signatures are externally prescribed.
        if node.trait_.is_some() { return; }
        let owner = node.self_ty.to_token_stream().to_string();
        let mut groups: BTreeMap<String, Vec<String>> = BTreeMap::new();
        for item in &node.items {
            let ImplItem::Fn(method) = item else { continue; };
            if Self::test_only(&method.attrs) { continue; }
            let sig = &method.sig;
            let inputs = sig.inputs.iter().map(|arg| match arg {
                FnArg::Receiver(r) => r.to_token_stream().to_string(),
                FnArg::Typed(t) => t.ty.to_token_stream().to_string(),
            }).collect::<Vec<_>>().join(", ");
            let output = match &sig.output {
                ReturnType::Default => "()".to_owned(),
                ReturnType::Type(_, ty) => ty.to_token_stream().to_string(),
            };
            let key = format!("{}{}{}{}{}{}({inputs}) -> {output} {}",
                sig.constness.to_token_stream(), sig.asyncness.to_token_stream(),
                sig.unsafety.to_token_stream(), sig.abi.to_token_stream(),
                sig.generics.to_token_stream(), sig.variadic.to_token_stream(),
                sig.generics.where_clause.to_token_stream());
            groups.entry(key).or_default().push(format!("{} at {}", sig.ident, self.at(sig.ident.span())));
        }
        for (signature, methods) in groups {
            if methods.len() > 1 {
                self.flag("duplicate-signatures", self.at(node.span()),
                    format!("WARNING {owner}: {signature}\n    {}", methods.join("\n    ")));
            }
        }
    }

    fn structural_report(&self) -> String {
        let mut counts = BTreeMap::new();
        for record in &self.structs { *counts.entry(record.name.clone()).or_insert(0usize) += 1; }
        let records: BTreeMap<_, _> = self.structs.iter().filter(|r| counts[&r.name] == 1)
            .map(|r| (r.name.clone(), r)).collect();
        let mut out = String::from("\nStructural complexity (worst complete path; worst structures last)\n");
        let mut shown = BTreeSet::new();
        for (rank, metric) in self.structural.iter().rev().enumerate() {
            use std::fmt::Write;
            let _ = writeln!(out, "\n{}. {}  ratio {:.2}", rank + 1, metric.path[0], metric.ratio());
            let _ = writeln!(out, "   {} | path depth {} | implemented layers {} | meaningful methods {} | test references {}",
                metric.location, metric.path.len(), metric.implemented, metric.methods, metric.test_refs);
            let _ = writeln!(out, "   Worst path: {}", metric.path.join(" -> "));
            records[&metric.path[0]].render_tree(self, &records, &mut BTreeSet::new(), &mut shown, "   ", "", &mut out);
        }
        if !shown.is_empty() {
            let mut locations = String::from("\nConsumer locations (one listing per displayed type; syntactic references)\n");
            for name in shown { records[&name].render_consumers(self, &mut locations); }
            locations.push_str(&out);
            return locations;
        }
        out
    }

    fn finish(&mut self) {
        let names: BTreeSet<_> = self.structs.iter().map(|s| s.name.clone()).collect();
        let mut findings = Vec::new();
        let mut counts = BTreeMap::new();
        for s in &self.structs { *counts.entry(s.name.clone()).or_insert(0usize) += 1; }
        let records: BTreeMap<_, _> = self.structs.iter().filter(|s| counts[&s.name] == 1).map(|s| (s.name.clone(), s)).collect();
        let mut structural = Vec::new();
        for s in &self.structs {
            let methods = self.methods.get(&s.name).copied().unwrap_or(0);
            let refs = self.references.get(&s.name).copied().unwrap_or(0);
            if counts[&s.name] == 1 {
                let mut best = None;
                s.worst_path(&records, self, &mut BTreeSet::new(), &mut Vec::new(), 0, 0, 0, &mut best);
                if let Some(mut metric) = best {
                    metric.location = s.location.clone();
                    structural.push(metric);
                }
            }
            if refs <= 2 { findings.push(("low-reference", s.location.clone(), format!("{}: {refs} syntactic path references; not a dead-code finding", s.name))); }
            if s.fields == 0 && methods > 0 && !self.trait_impls.contains(&s.name) {
                findings.push(("behavior-only", s.location.clone(), format!("{}: zero fields, {methods} inherent methods, no explicit trait impl found", s.name)));
            }
            if let Some(inner) = &s.inner {
                findings.push(("wrappers", s.location.clone(), format!("{} single field of type {inner}; {methods} inherent methods; review type semantics", s.name)));
            }
        }
        for (loc, name, args) in &self.functions {
            let owners: Vec<_> = args.iter().filter(|a| names.contains(*a)).collect();
            if !owners.is_empty() { findings.push(("ownership", loc.clone(), format!("{name}: candidate input owners {owners:?}; check algorithm owner and dependencies"))); }
        }
        structural.sort_by(|a, b| b.ratio().total_cmp(&a.ratio())
            .then_with(|| b.path.len().cmp(&a.path.len())).then_with(|| a.location.cmp(&b.location)));
        self.structural = structural;
        for (kind, loc, detail) in findings { self.flag(kind, loc, detail); }
    }
}

impl<'ast> Visit<'ast> for Audit {
    fn visit_item_struct(&mut self, node: &'ast ItemStruct) {
        let name = node.ident.to_string();
        let location = self.at(node.span());
        if self.depth > 0 { self.flag("local-structs", location.clone(), name.clone()); }
        let mut children = FieldTypes::default();
        for field in &node.fields { children.visit_type(&field.ty); }
        let derives = node.attrs.iter().filter(|a| a.path().is_ident("derive"))
            .filter_map(|a| a.parse_args_with(syn::punctuated::Punctuated::<syn::Path, Token![,]>::parse_terminated).ok())
            .flatten().map(|p| p.segments.iter().map(|s| s.ident.to_string()).collect::<Vec<_>>().join("::")).collect();
        self.structs.push(Record { derives, children: children.0, name, location, fields: node.fields.len(), inner: if node.fields.len() == 1 { node.fields.iter().next().and_then(|f| type_name(&f.ty)) } else { None } });
        visit::visit_item_struct(self, node);
    }
    fn visit_item_mod(&mut self, node: &'ast ItemMod) {
        if !Self::test_only(&node.attrs) { visit::visit_item_mod(self, node); }
    }
    fn visit_item_fn(&mut self, node: &'ast ItemFn) {
        if Self::test_only(&node.attrs) { return; }
        if self.in_library {
            self.library_free_functions += 1;
            self.flag("library-functions", self.at(node.span()), node.sig.ident.to_string());
        }
        let args = node.sig.inputs.iter().filter_map(|a| match a { FnArg::Typed(t) => type_name(&t.ty), _ => None }).collect();
        self.functions.push((self.at(node.span()), node.sig.ident.to_string(), args));
        self.depth += 1;
        visit::visit_item_fn(self, node);
        self.depth -= 1;
    }
    fn visit_item_impl(&mut self, node: &'ast ItemImpl) {
        if Self::test_only(&node.attrs) { return; }
        self.check_duplicate_signatures(node);
        if let Some(owner) = type_name(&node.self_ty) {
            let count = node.items.iter().filter(|item| matches!(item,
                ImplItem::Fn(f) if !Self::test_only(&f.attrs) && meaningful(&f.block))).count();
            *self.meaningful_methods.entry(owner).or_default() += count;
        }
        if node.trait_.is_some() {
            if let Some(owner) = type_name(&node.self_ty) { self.trait_impls.insert(owner); }
        } else {
            if let Some(owner) = type_name(&node.self_ty) {
                *self.methods.entry(owner.clone()).or_default() += node.items.iter().filter(|i| matches!(i, ImplItem::Fn(_))).count();
                for item in &node.items {
                    if let ImplItem::Fn(f) = item {
                        if let [Stmt::Expr(expr, _)] = f.block.stmts.as_slice() {
                            if let Expr::MethodCall(call) = expr {
                                if matches!(&*call.receiver, Expr::Field(field) if matches!(&*field.base, Expr::Path(p) if p.path.is_ident("self"))) && !ordinary_accessor(&f.sig.ident.to_string(), call) {
                                    self.flag("forwarding", self.at(f.span()), format!("{owner}::{} delegates to a field", f.sig.ident));
                                }
                            }
                        }
                    }
                }
            }
        }
        visit::visit_item_impl(self, node);
    }
    fn visit_impl_item_fn(&mut self, node: &'ast ImplItemFn) {
        self.depth += 1;
        visit::visit_impl_item_fn(self, node);
        self.depth -= 1;
    }
    fn visit_expr_if(&mut self, node: &'ast ExprIf) {
        if let Expr::Unary(u) = &*node.cond {
            if matches!(u.op, UnOp::Not(_)) {
                if let Expr::MethodCall(c) = &*u.expr {
                    if c.method == "contains" {
                        for stmt in &node.then_branch.stmts {
                            if let Stmt::Expr(Expr::MethodCall(p), _) = stmt {
                                if p.method == "push" && same_receiver(&c.receiver, &p.receiver) {
                                    self.flag("membership", self.at(node.span()), "contains followed by push on same receiver; check ordering requirements".into());
                                }
                            }
                        }
                    }
                }
            }
        }
        visit::visit_expr_if(self, node);
    }
}

fn member_eq(a: &Member, b: &Member) -> bool {
    match (a, b) {
        (Member::Named(a), Member::Named(b)) => a == b,
        (Member::Unnamed(a), Member::Unnamed(b)) => a.index == b.index,
        _ => false,
    }
}

fn same_receiver(a: &Expr, b: &Expr) -> bool {
    match (a, b) {
        (Expr::Path(a), Expr::Path(b)) => a.path.segments.iter().map(|s| &s.ident).eq(b.path.segments.iter().map(|s| &s.ident)),
        (Expr::Field(a), Expr::Field(b)) => member_eq(&a.member, &b.member) && same_receiver(&a.base, &b.base),
        _ => false,
    }
}

fn main() -> std::result::Result<(), Box<dyn std::error::Error>> {
    let mut args = env::args().skip(1);
    let root = args.next().unwrap_or_else(|| ".".into());
    if root == "--help" || root == "-h" {
        println!("lumrik-audit [workspace-root] [all|library-functions|ownership|wrappers|forwarding|low-reference|behavior-only|nested-data|local-structs|membership|duplicate-signatures|metrics]");
        return Ok(());
    }
    let filter = args.next().unwrap_or_else(|| "all".into());
    let filter = if filter == "unused" { eprintln!("unused is deprecated; use low-reference (not dead code)"); "low-reference".into() } else { filter };
    let filter = if filter == "data-only" { eprintln!("data-only is deprecated; use nested-data"); "nested-data".into() } else { filter };
    if !matches!(filter.as_str(), "all" | "library-functions" | "ownership" | "wrappers" | "forwarding" | "low-reference" | "behavior-only" | "nested-data" | "local-structs" | "membership" | "duplicate-signatures" | "metrics") || args.next().is_some() { return Err("invalid arguments; see --help".into()); }
    let mut audit = Audit::default();
    let root = PathBuf::from(root);
    let crates = root.join("crates");
    let scan_root = if crates.is_dir() { &crates } else { &root };
    for entry in fs::read_dir(scan_root)? {
        let dir = entry?.path();
        if dir.file_name().is_some_and(|n| n == "rust-htslib") { continue; }
        let lib = dir.join("src/lib.rs");
        if lib.is_file() { audit.library_modules(&lib, lib.parent().unwrap())?; }
    }
    let lib = scan_root.join("src/lib.rs");
    if lib.is_file() { audit.library_modules(&lib, lib.parent().unwrap())?; }
    audit.scan(scan_root)?;
    audit.scan_references(scan_root)?;
    audit.finish();
    eprintln!("reference_files={} reference_parse_failures={}", audit.reference_files, audit.reference_failures);
    if filter == "metrics" {
        println!("category\tlocation\tdetail");
        for m in &audit.structural {
            println!("nested-data\t{}\tratio={:.2} data_depth={} implementation_depth={} meaningful_methods={} test_path_refs={} path={}",
                m.location, m.ratio(), m.path.len(), m.implemented, m.methods, m.test_refs, m.path.join(" -> "));
        }
    } else {
        let mut category = "";
        for (kind, loc, detail) in &audit.findings {
            if filter == "all" || filter == *kind {
                if category != kind.as_str() { println!("\n{}\n{}", kind, "-".repeat(kind.len())); category = kind; }
                println!("  {detail}\n    {loc}");
            }
        }
        if matches!(filter.as_str(), "all" | "nested-data") { print!("{}", audit.structural_report()); }
    }
    eprintln!("files={} lines={} structs={} free_functions={} inherent_methods={} findings={} parse_failures={}", audit.files, audit.lines, audit.structs.len(), audit.functions.len(), audit.methods.values().sum::<usize>(), audit.findings.len(), audit.failures);
    eprintln!("library_free_functions={}", audit.library_free_functions);
    if audit.failures > 0 || audit.reference_failures > 0 { return Err("audit incomplete: parse failures".into()); }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn duplicate_signatures_ignore_names_but_preserve_types() {
        let file = syn::parse_file(r#"
            struct Mapper;
            impl Mapper {
                fn map(&self, seq: &[u8]) -> usize { 0 }
                fn find(&self, read: &[u8]) -> usize { 1 }
                fn mutate(&mut self, read: &[u8]) -> usize { 0 }
                fn other(&self, read: &[u8]) -> bool { false }
                fn reset(&mut self) {}
                fn clear(&mut self) -> () {}
            }
            impl Mapper { fn separate(&self, read: &[u8]) -> usize { 0 } }
            impl Default for Mapper { fn default() -> Self { Self } }
        "#).unwrap();
        let mut audit = Audit::default();
        audit.visit_file(&file);
        let warnings: Vec<_> = audit.findings.iter().filter(|f| f.0 == "duplicate-signatures").collect();
        assert_eq!(warnings.len(), 2);
        assert!(warnings.iter().any(|f| f.2.contains("map at") && f.2.contains("find at")));
        assert!(warnings.iter().any(|f| f.2.contains("reset at") && f.2.contains("clear at")));
        assert!(!warnings.iter().any(|f| f.2.contains("mutate at") || f.2.contains("separate at")));
    }
    #[test]
    fn distinguishes_behavior_and_trait_strategies() {
        let file = syn::parse_file("struct Processor; impl Processor { fn run() {} } struct Strategy; impl Default for Strategy { fn default() -> Self { Self } } struct Data { value: u32 }").unwrap();
        let mut audit = Audit::default();
        audit.visit_file(&file);
        audit.finish();
        assert_eq!(audit.findings.iter().filter(|f| f.0 == "behavior-only").count(), 1);
        assert!(!audit.findings.iter().any(|f| f.0 == "nested-data"));
        assert!(!audit.findings.iter().any(|f| f.0 == "unused"));
    }
    #[test]
    fn consumers_are_distinct_and_exclude_own_methods() {
        let file = syn::parse_file("#[derive(clap::Parser)] struct Data { n:u32 } impl Data { fn own(&self) { Data::new(); } } fn use_data(d: Data) { Data::new(); Data::new(); } #[test] fn check() { Data::new(); }").unwrap();
        let mut scan = ReferenceScan::default();
        scan.visit_file(&file);
        assert_eq!(scan.consumers["Data"].len(), 1);
        assert_eq!(scan.test_consumers["Data"].len(), 1);
        let mut audit = Audit::default();
        audit.visit_file(&file);
        assert!(audit.structs[0].derives.contains("clap::Parser"));
    }
    #[test]
    fn report_ends_with_worst_structure() {
        let file = syn::parse_file("struct Leaf { n:u32 } struct Mid { leaf:Leaf } struct Root { mid:Mid }").unwrap();
        let mut audit = Audit::default();
        audit.visit_file(&file);
        audit.finish();
        let report = audit.structural_report();
        assert!(report.find("Consumer locations").unwrap() < report.find("Structural complexity").unwrap());
        assert!(report.find("1. Mid  ratio").unwrap() < report.find("2. Root  ratio").unwrap());
    }
    #[test]
    fn report_lists_consumer_locations_once() {
        let file = syn::parse_file("struct Data { n:u32 } struct Root { data:Data } struct Other { data:Data } impl Other { fn consume(d: Data) { Data::new(); } } #[test] fn check() { Data::new(); }").unwrap();
        let mut scan = ReferenceScan::default();
        scan.location = "src/example.rs".into();
        scan.visit_file(&file);
        let mut audit = Audit::default();
        audit.visit_file(&file);
        audit.consumers = scan.consumers;
        audit.test_consumers = scan.test_consumers;
        audit.finish();
        let report = audit.structural_report();
        assert_eq!(report.matches("  Other::consume\n").count(), 1);
        assert_eq!(report.matches("  check\n").count(), 1);
        assert!(report.contains("src/example.rs:1:"));
    }
    #[test]
    fn references_include_test_modules() {
        let file = syn::parse_file("#[cfg(test)] mod tests { fn check() { Data::new(); } }").unwrap();
        let mut scan = ReferenceScan::default();
        scan.visit_file(&file);
        assert_eq!(scan.counts.get("Data"), Some(&1));
        assert_eq!(scan.test_counts.get("Data"), Some(&1));
    }
    #[test]
    fn depth_not_width_and_cycles_terminate() {
        let file = syn::parse_file("struct Wide { a:u32,b:u32,c:u32,d:u32 } struct Leaf { n:u32 } struct Mid { leaves:Vec<Leaf> } struct Root { mid:Option<Box<Mid>> } struct Cycle { next:Option<Box<Cycle>> }").unwrap();
        let mut audit = Audit::default();
        audit.visit_file(&file);
        audit.finish();
        let nested = &audit.structural;
        assert_eq!(nested.len(), 2);
        assert_eq!(nested[0].path.join(" -> "), "Root -> Mid -> Leaf");
        assert_eq!(nested[0].ratio(), 3.0);
    }
    #[test]
    fn forwarding_excludes_queries_but_keeps_processing() {
        let file = syn::parse_file("struct Owner { inner: Worker } impl Owner { fn len(&self)->usize { self.inner.len() } fn get(&self, i:usize) { self.inner.get(i) } fn run(&mut self) { self.inner.run() } }").unwrap();
        let mut audit = Audit::default();
        audit.visit_file(&file);
        audit.finish();
        let forwards: Vec<_> = audit.findings.iter().filter(|f| f.0 == "forwarding").collect();
        assert_eq!(forwards.len(), 1);
        assert!(forwards[0].2.contains("Owner::run"));
    }
    #[test]
    fn implemented_layers_reduce_ratio() {
        let file = syn::parse_file("struct Leaf { n:u32 } struct Mid { leaf:Leaf } struct Root { mid:Mid } impl Leaf { fn increment(&mut self) { self.n += 1; } } impl Mid { fn run(&mut self) { self.leaf.increment(); } } impl Root { fn reset(&mut self) { self.mid.leaf.n = 0; } }").unwrap();
        let mut audit = Audit::default();
        audit.visit_file(&file);
        audit.finish();
        let root = audit.structural.iter().find(|m| m.path[0] == "Root").unwrap();
        assert_eq!(root.path.join(" -> "), "Root -> Mid -> Leaf");
        assert_eq!(root.implemented, 2);
        assert_eq!(root.ratio(), 1.5);
        assert_eq!(audit.meaningful_methods["Mid"], 0);
    }
    #[test]
    fn report_shows_alternative_branches() {
        let file = syn::parse_file("struct A { b:B, c:C } struct B { n:u32 } struct C { n:u32 }").unwrap();
        let mut audit = Audit::default();
        audit.visit_file(&file);
        audit.finish();
        let report = audit.structural_report();
        assert!(report.contains("├── B | meaningful methods: 0"));
        assert!(report.contains("└── C | meaningful methods: 0"));
    }
    #[test]
    fn detects_candidates() {
        let file = syn::parse_file("struct Data { values: Vec<u32> } impl Data { fn len(&self)->usize { self.values.len() } fn clear(&mut self) { self.values.clear() } } fn add(d: &mut Data, x:u32) { if !d.values.contains(&x) { d.values.push(x); } struct Local; }").unwrap();
        let mut audit = Audit::default();
        audit.visit_file(&file);
        audit.finish();
        for kind in ["ownership", "wrappers", "forwarding", "membership", "local-structs"] { assert!(audit.findings.iter().any(|f| f.0 == kind), "missing {kind}"); }
    }
}
