//! Just enough XML to read a 3MF model part.
//!
//! A 3MF model is a regular document of elements and attributes: the
//! meshes are thousands of `<vertex x=… y=… z=…/>`, and what matters is
//! the element names, their attributes, and which namespace each belongs
//! to, since the core specification and its extensions share element
//! names and tell them apart only by namespace. This reads exactly that
//! (start and end tags, attributes with their entity escapes resolved,
//! namespace prefixes resolved to their URIs) and skips text, comments,
//! processing instructions, CDATA and the document type, but for the text
//! of an element whose caller asks for it.

use std::borrow::Cow;
use std::rc::Rc;

use ogeom_core::{OgeomResult, ogeom_bail};

/// The namespace `xml:` is bound to without a declaration.
const XML_NAMESPACE: &str = "http://www.w3.org/XML/1998/namespace";

/// An element opened, with its attributes; `empty` when it closes itself.
#[derive(Debug)]
pub(crate) struct Start<'a> {
    /// The namespace URI, empty for none, shared with its declaration.
    pub namespace: Rc<str>,
    /// The name without its prefix.
    pub local: &'a str,
    /// `(namespace, local name, value)`. An unprefixed attribute is in no
    /// namespace, whatever the element's default.
    pub attributes: Vec<(Rc<str>, &'a str, Cow<'a, str>)>,
    /// Whether the element is `<… />`, which has no end event.
    pub empty: bool,
}

impl Start<'_> {
    /// The value of an unprefixed attribute.
    pub fn get(&self, name: &str) -> Option<&str> {
        self.attributes
            .iter()
            .find(|(ns, local, _)| ns.is_empty() && *local == name)
            .map(|(_, _, v)| v.as_ref())
    }

    /// The value of an attribute in a namespace.
    pub fn get_in(&self, namespace: &str, name: &str) -> Option<&str> {
        self.attributes
            .iter()
            .find(|(ns, local, _)| &**ns == namespace && *local == name)
            .map(|(_, _, v)| v.as_ref())
    }
}

/// One step through the document.
#[derive(Debug)]
pub(crate) enum Event<'a> {
    /// An element opened.
    Start(Start<'a>),
    /// An element closed, by `</…>` or by being empty.
    End,
}

/// How far one document may go: what each element and string may hold,
/// checked before what they hold is built.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Limits {
    /// How deep elements may nest.
    pub nesting: usize,
    /// How many attributes one element may carry.
    pub attributes: usize,
    /// How many bytes one tag may span, from `<` to `>`.
    pub tag: usize,
    /// How many bytes one attribute value or one run of text may hold.
    pub text: usize,
}

impl Limits {
    /// 256 deep, 4096 attributes, a 1 MiB tag and 64 KiB strings: far past
    /// any model part, and each element's lists are a few megabytes at
    /// most.
    pub(crate) const DEFAULT: Self = Self {
        nesting: 256,
        attributes: 4096,
        tag: 1 << 20,
        text: 64 << 10,
    };
}

/// A pull reader over one document.
pub(crate) struct Reader<'a> {
    text: &'a str,
    at: usize,
    /// The prefixes each open element declares, the default namespace
    /// under the empty prefix.
    scopes: Vec<Vec<&'a str>>,
    /// Each prefix's namespaces, innermost last, each built once where it
    /// is declared and shared by every name in it: a name is resolved by
    /// one lookup, however deep it stands.
    bound: ogeom_core::FastMap<&'a str, Vec<Rc<str>>>,
    /// The namespaces no declaration makes: none, and `xml:`'s.
    none: Rc<str>,
    xml: Rc<str>,
    limits: Limits,
    /// An empty element's end, still to be returned after its start.
    owed_end: bool,
}

impl<'a> Reader<'a> {
    #[cfg(test)]
    pub(crate) fn new(text: &'a str) -> Self {
        Self::within(text, Limits::DEFAULT)
    }

    /// A reader that refuses a document past `limits`.
    pub(crate) fn within(text: &'a str, limits: Limits) -> Self {
        Self {
            text: text.strip_prefix('\u{feff}').unwrap_or(text),
            at: 0,
            scopes: Vec::new(),
            bound: ogeom_core::FastMap::default(),
            none: Rc::from(""),
            xml: Rc::from(XML_NAMESPACE),
            limits,
            owed_end: false,
        }
    }

    /// Close the innermost open element's scope.
    fn close(&mut self) -> bool {
        let Some(scope) = self.scopes.pop() else {
            return false;
        };
        for prefix in scope {
            if let Some(uris) = self.bound.get_mut(prefix) {
                uris.pop();
            }
        }
        true
    }

    /// The next start or end, or `None` at the end of the document.
    pub(crate) fn next(&mut self) -> OgeomResult<Option<Event<'a>>> {
        if self.owed_end {
            self.owed_end = false;
            self.close();
            return Ok(Some(Event::End));
        }
        let bytes = self.text.as_bytes();
        loop {
            let Some(offset) = memchr(b'<', &bytes[self.at..]) else {
                return Ok(None);
            };
            self.at += offset;
            let rest = &self.text[self.at..];
            if rest.starts_with("<!--") {
                self.skip_past("-->")?;
            } else if rest.starts_with("<![CDATA[") {
                self.skip_past("]]>")?;
            } else if rest.starts_with("<?") {
                self.skip_past("?>")?;
            } else if rest.starts_with("<!") {
                // A document type; an internal subset would need its own
                // bracket matching, which no model part has.
                self.skip_past(">")?;
            } else if rest.starts_with("</") {
                self.skip_past(">")?;
                if !self.close() {
                    ogeom_bail!(Construction, "the XML closes an element it never opened");
                }
                return Ok(Some(Event::End));
            } else {
                return self.start().map(|s| Some(Event::Start(s)));
            }
        }
    }

    /// Skip the rest of the element just opened, children and all.
    pub(crate) fn skip(&mut self) -> OgeomResult<()> {
        let mut depth = 1_usize;
        while depth > 0 {
            match self.next()? {
                Some(Event::Start(_)) => depth += 1,
                Some(Event::End) => depth -= 1,
                None => ogeom_bail!(Construction, "the XML ends inside an element"),
            }
        }
        Ok(())
    }

    /// The character data that follows the element just opened, up to its
    /// first child or its end: as written, not trimmed, its entity escapes
    /// resolved and its line ends normalised as XML does, CDATA sections
    /// kept as they stand and comments and processing instructions
    /// dropped; refused past the limit on a string. The reader stays where
    /// it is.
    pub(crate) fn text(&self) -> OgeomResult<String> {
        let mut out = String::new();
        if self.owed_end {
            return Ok(out);
        }
        let mut rest = &self.text[self.at..];
        loop {
            let end = memchr(b'<', rest.as_bytes()).unwrap_or(rest.len());
            out.push_str(&unescape(&line_ends(&rest[..end])));
            rest = &rest[end..];
            let (marker, kept) = if let Some(after) = rest.strip_prefix("<![CDATA[") {
                rest = after;
                ("]]>", true)
            } else if let Some(after) = rest.strip_prefix("<!--") {
                rest = after;
                ("-->", false)
            } else if let Some(after) = rest.strip_prefix("<?") {
                rest = after;
                ("?>", false)
            } else {
                break;
            };
            let Some(close) = rest.find(marker) else {
                ogeom_bail!(Construction, "the XML ends inside a {marker} construct");
            };
            if kept {
                out.push_str(&line_ends(&rest[..close]));
            }
            rest = &rest[close + marker.len()..];
            if out.len() > self.limits.text {
                break;
            }
        }
        if out.len() > self.limits.text {
            ogeom_bail!(
                Construction,
                "the XML holds a text of more than {} bytes",
                self.limits.text
            );
        }
        Ok(out)
    }

    fn skip_past(&mut self, marker: &str) -> OgeomResult<()> {
        match self.text[self.at..].find(marker) {
            Some(i) => {
                self.at += i + marker.len();
                Ok(())
            }
            None => ogeom_bail!(Construction, "the XML ends inside a {marker} construct"),
        }
    }

    fn start(&mut self) -> OgeomResult<Start<'a>> {
        let text = self.text;
        let bytes = text.as_bytes();
        let mut at = self.at + 1;
        let name_start = at;
        while at < bytes.len() && !is_space(bytes[at]) && bytes[at] != b'>' && bytes[at] != b'/' {
            at += 1;
        }
        let name = &text[name_start..at];
        let tag_start = self.at;
        let mut raw: Vec<(&'a str, &'a str)> = Vec::new();
        let empty;
        loop {
            if at - tag_start > self.limits.tag {
                ogeom_bail!(
                    Construction,
                    "the XML tag {} spans more than {} bytes",
                    clip(name),
                    self.limits.tag
                );
            }
            while at < bytes.len() && is_space(bytes[at]) {
                at += 1;
            }
            match bytes.get(at) {
                None => ogeom_bail!(Construction, "the XML ends inside the tag {}", clip(name)),
                Some(b'>') => {
                    empty = false;
                    at += 1;
                    break;
                }
                Some(b'/') => {
                    if bytes.get(at + 1) != Some(&b'>') {
                        ogeom_bail!(Construction, "the tag {} has a stray slash", clip(name));
                    }
                    empty = true;
                    at += 2;
                    break;
                }
                Some(_) => {}
            }
            let key_start = at;
            while at < bytes.len() && bytes[at] != b'=' && !is_space(bytes[at]) {
                at += 1;
            }
            let key = &text[key_start..at];
            while at < bytes.len() && is_space(bytes[at]) {
                at += 1;
            }
            if bytes.get(at) != Some(&b'=') {
                ogeom_bail!(
                    Construction,
                    "the attribute {} on {} has no value",
                    clip(key),
                    clip(name)
                );
            }
            at += 1;
            while at < bytes.len() && is_space(bytes[at]) {
                at += 1;
            }
            let quote = match bytes.get(at) {
                Some(&q @ (b'"' | b'\'')) => q,
                _ => ogeom_bail!(
                    Construction,
                    "the attribute {} on {} is not quoted",
                    clip(key),
                    clip(name)
                ),
            };
            at += 1;
            let Some(len) = memchr(quote, &bytes[at..]) else {
                ogeom_bail!(
                    Construction,
                    "the attribute {} on {} is not closed",
                    clip(key),
                    clip(name)
                );
            };
            if len > self.limits.text {
                ogeom_bail!(
                    Construction,
                    "the attribute {} on {} holds more than {} bytes",
                    clip(key),
                    clip(name),
                    self.limits.text
                );
            }
            if raw.len() >= self.limits.attributes {
                ogeom_bail!(
                    Construction,
                    "the XML tag {} carries more than {} attributes",
                    clip(name),
                    self.limits.attributes
                );
            }
            raw.push((key, &text[at..at + len]));
            at += len + 1;
        }
        self.at = at;

        if self.scopes.len() >= self.limits.nesting {
            ogeom_bail!(
                Construction,
                "the XML nests elements more than {} deep",
                self.limits.nesting
            );
        }
        let mut scope = Vec::new();
        for &(key, value) in &raw {
            let prefix = if key == "xmlns" {
                ""
            } else if let Some(prefix) = key.strip_prefix("xmlns:") {
                prefix
            } else {
                continue;
            };
            scope.push(prefix);
            self.bound
                .entry(prefix)
                .or_default()
                .push(Rc::from(unescape(value).as_ref()));
        }
        self.scopes.push(scope);
        let (prefix, local) = split(name);
        let namespace = self.resolve(prefix, name)?;
        let mut attributes = Vec::with_capacity(raw.len());
        for (key, value) in raw {
            if key == "xmlns" || key.starts_with("xmlns:") {
                continue;
            }
            let (prefix, local) = split(key);
            let namespace = if prefix.is_empty() {
                Rc::clone(&self.none)
            } else {
                self.resolve(prefix, key)?
            };
            attributes.push((namespace, local, unescape(value)));
        }
        self.owed_end = empty;
        Ok(Start {
            namespace,
            local,
            attributes,
            empty,
        })
    }

    /// The namespace `prefix` is bound to where the reader stands, shared
    /// with every element that uses it.
    pub(crate) fn namespace(&self, prefix: &str) -> Option<Rc<str>> {
        self.bound.get(prefix).and_then(|uris| uris.last()).cloned()
    }

    fn resolve(&self, prefix: &str, name: &str) -> OgeomResult<Rc<str>> {
        if prefix == "xml" {
            return Ok(Rc::clone(&self.xml));
        }
        if let Some(uri) = self.bound.get(prefix).and_then(|uris| uris.last()) {
            return Ok(Rc::clone(uri));
        }
        if prefix.is_empty() {
            return Ok(Rc::clone(&self.none));
        }
        ogeom_bail!(
            Construction,
            "the XML name {} uses an undeclared prefix",
            clip(name)
        )
    }
}

/// The most bytes of a name, key or label a warning or an error quotes.
pub(crate) const QUOTED: usize = 128;

/// `text` cut to at most [`QUOTED`] bytes, at a character's boundary.
pub(crate) fn clip(text: &str) -> &str {
    let mut end = text.len().min(QUOTED);
    while !text.is_char_boundary(end) {
        end -= 1;
    }
    &text[..end]
}

fn split(name: &str) -> (&str, &str) {
    name.split_once(':').unwrap_or(("", name))
}

fn is_space(b: u8) -> bool {
    matches!(b, b' ' | b'\t' | b'\n' | b'\r')
}

/// Line ends as XML reads them: a carriage return and line feed, or a
/// carriage return alone, become one line feed.
fn line_ends(text: &str) -> Cow<'_, str> {
    if text.contains('\r') {
        Cow::Owned(text.replace("\r\n", "\n").replace('\r', "\n"))
    } else {
        Cow::Borrowed(text)
    }
}

fn memchr(needle: u8, haystack: &[u8]) -> Option<usize> {
    haystack.iter().position(|&b| b == needle)
}

/// Resolve the five named entities and numeric character references.
/// Anything else after an ampersand is left as it stands.
pub(crate) fn unescape(value: &str) -> Cow<'_, str> {
    if !value.contains('&') {
        return Cow::Borrowed(value);
    }
    let mut out = String::with_capacity(value.len());
    let mut rest = value;
    while let Some(i) = rest.find('&') {
        out.push_str(&rest[..i]);
        rest = &rest[i..];
        let Some(end) = rest.find(';') else {
            break;
        };
        let entity = &rest[1..end];
        let resolved = match entity {
            "amp" => Some('&'),
            "lt" => Some('<'),
            "gt" => Some('>'),
            "quot" => Some('"'),
            "apos" => Some('\''),
            _ => entity
                .strip_prefix("#x")
                .and_then(|h| u32::from_str_radix(h, 16).ok())
                .or_else(|| entity.strip_prefix('#').and_then(|d| d.parse().ok()))
                .and_then(char::from_u32),
        };
        match resolved {
            Some(c) => {
                out.push(c);
                rest = &rest[end + 1..];
            }
            None => {
                out.push('&');
                rest = &rest[1..];
            }
        }
    }
    out.push_str(rest);
    Cow::Owned(out)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, reason = "test code")]
    use super::{Event, Reader};

    #[test]
    fn a_prefix_declared_inside_holds_only_there() {
        let text = r#"<a xmlns="urn:1"><b xmlns="urn:2"><c/></b><d/></a>"#;
        let mut reader = Reader::new(text);
        let mut seen = Vec::new();
        while let Some(event) = reader.next().unwrap() {
            if let Event::Start(s) = event {
                seen.push((s.local, s.namespace.to_string()));
            }
        }
        let want = [
            ("a", "urn:1"),
            ("b", "urn:2"),
            ("c", "urn:2"),
            ("d", "urn:1"),
        ];
        assert_eq!(seen, want.map(|(l, n)| (l, n.to_owned())).to_vec());
    }

    #[test]
    fn elements_nested_past_the_limit_are_refused() {
        let text = format!("{}{}", "<a>".repeat(5), "</a>".repeat(5));
        let mut reader = Reader::within(
            &text,
            super::Limits {
                nesting: 4,
                ..super::Limits::DEFAULT
            },
        );
        let error = loop {
            match reader.next() {
                Ok(Some(_)) => {}
                Ok(None) => panic!("read past the limit"),
                Err(e) => break e.to_string(),
            }
        };
        assert!(error.contains("more than 4 deep"), "{error}");
        let mut reader = Reader::within(
            &text,
            super::Limits {
                nesting: 5,
                ..super::Limits::DEFAULT
            },
        );
        while reader.next().unwrap().is_some() {}
    }

    #[test]
    fn prefixes_resolve_to_their_namespaces() {
        let text = r#"<?xml version="1.0"?><!-- a note --><a xmlns="urn:core" xmlns:p="urn:p"><p:b p:path="/x" n="1 &amp; 2"/></a>"#;
        let mut reader = Reader::new(text);
        let Some(Event::Start(a)) = reader.next().unwrap() else {
            panic!("a start");
        };
        assert_eq!((a.namespace.as_ref(), a.local), ("urn:core", "a"));
        let Some(Event::Start(b)) = reader.next().unwrap() else {
            panic!("a start");
        };
        assert_eq!(
            (b.namespace.as_ref(), b.local, b.empty),
            ("urn:p", "b", true)
        );
        assert_eq!(b.get_in("urn:p", "path"), Some("/x"));
        assert_eq!(b.get("n"), Some("1 & 2"));
        assert!(matches!(reader.next().unwrap(), Some(Event::End)));
        assert!(matches!(reader.next().unwrap(), Some(Event::End)));
        assert!(reader.next().unwrap().is_none());
    }

    /// A declared namespace, escapes and all, is built once and shared by
    /// every element and attribute that uses it.
    #[test]
    fn a_declared_namespace_is_shared_not_copied() {
        let uri = format!("urn:{}&amp;end", "u".repeat(60_000));
        let text = format!(r#"<a xmlns:x="{uri}"><x:b x:p="1" x:q="2"/><x:c x:r="3"/></a>"#);
        let mut reader = Reader::new(&text);
        let mut seen = Vec::new();
        while let Some(event) = reader.next().unwrap() {
            if let Event::Start(s) = event
                && s.local != "a"
            {
                seen.push(s.namespace.clone());
                seen.extend(s.attributes.iter().map(|(ns, _, _)| ns.clone()));
            }
        }
        assert_eq!(seen.len(), 5);
        assert!(seen[0].ends_with("u&end"), "unescaped once");
        assert!(seen.iter().all(|ns| std::rc::Rc::ptr_eq(ns, &seen[0])));
    }

    /// A tag past its limit is named, cut at a character's boundary where
    /// the cut would fall inside one, not panicking.
    #[test]
    fn a_long_tag_named_in_several_byte_characters_is_refused() {
        let name = format!("{}{}", "a".repeat(63), "é".repeat(40));
        let text = format!(r#"<{name} k="{}"/>"#, "v".repeat(600));
        let mut reader = Reader::within(
            &text,
            super::Limits {
                tag: 500,
                ..super::Limits::DEFAULT
            },
        );
        let error = reader.next().unwrap_err().to_string();
        let quoted = format!("{}{} ", "a".repeat(63), "é".repeat(32));
        assert!(
            error.contains(&format!("the XML tag {quoted}spans more than 500 bytes")),
            "{error}"
        );
    }

    /// An attribute key with no value is named, cut to what a message
    /// quotes, however long it runs.
    #[test]
    fn a_runaway_attribute_key_is_quoted_short() {
        let text = format!("<a {}>", "k".repeat(500_000));
        let error = Reader::new(&text).next().unwrap_err().to_string();
        assert!(error.contains("has no value"), "{error}");
        assert!(error.len() < 2 * super::QUOTED + 100, "{}", error.len());
    }
}
