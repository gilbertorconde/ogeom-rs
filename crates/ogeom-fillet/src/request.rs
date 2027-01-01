//! One edge-blend request: every edge with its section and the options of
//! the operation, read as one set (ADR 0001, section 3, and amendment "the
//! public request"; docs/design/1265-fillet-request.md).
//!
//! The request picks the existing call that builds what it asks and hands
//! it the arguments that call takes, so each refusal text is that call's
//! own. A combination no call builds is refused by name.

use ogeom_algo::{Built, History};
use ogeom_core::{OgeomError, OgeomResult, Tolerances, ogeom_err};
use ogeom_topo::{Model, Shape};

use crate::limit::{BlendSizing, DistanceLawSize, LawSize};
use crate::{
    BlendLimit, BlendRefusal, Chamfer, ChamferCorner, FilletCorner, LawStation, Overflow,
    RadiusLaw, RoundProfile, Setbacks,
};

/// Every edge blend of one operation, read as one set (ADR 0001, section 3).
/// The order edges are added in carries no meaning for the shape built; it
/// only numbers them for [`BlendRefusal::edges`] and
/// [`BlendRefusal::culprits`], chains flattened into their edges.
///
/// Each option is a method, and each has the default of the call without
/// it: setback round corners, facet chamfer corners, no setback corners at
/// vertices, every [`Overflow`] behaviour on. A corner option names no
/// blend of a request without that kind (the round corner of bevels alone)
/// and is not read there.
///
/// ```
/// # use ogeom_core::Tolerances;
/// # use ogeom_fillet::BlendRequest;
/// # use ogeom_math::Frame;
/// # use ogeom_topo::{Model, ShapeType, explore_unique};
/// let tol = Tolerances::millimetres();
/// let mut model = Model::new();
/// let block = ogeom_algo::make_box(&mut model, Frame::WORLD, (20.0, 20.0, 10.0), tol)?.shape;
/// let edges = explore_unique(&model, &block, ShapeType::Edge)?;
/// let rounded = BlendRequest::new()
///     .round(edges[..1].iter().cloned(), 2.0)
///     .build(&mut model, &block, tol)?;
/// # let _ = rounded;
/// # Ok::<(), ogeom_core::OgeomError>(())
/// ```
#[derive(Debug, Clone, Default)]
#[must_use]
pub struct BlendRequest {
    entries: Vec<Entry>,
    round_corner: FilletCorner,
    chamfer_corner: ChamferCorner,
    setbacks: Vec<(Shape, Setbacks)>,
    overflow: Overflow,
}

/// What one blend sweeps along its edge or chain.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub enum BlendSection {
    /// A circular round: the rolling ball of this radius.
    Round(f64),
    /// A round whose radius follows the law along the chain.
    RoundLaw(RadiusLaw),
    /// A round meeting `face` `on_face` from the edge and the other face
    /// `on_other` from it, its section `profile` between the contacts.
    RoundDistances {
        /// The face the first distance runs along.
        face: Shape,
        /// The distance along `face`.
        on_face: f64,
        /// The distance along the edge's other face.
        on_other: f64,
        /// The section between the two contacts.
        profile: RoundProfile,
    },
    /// As [`BlendSection::RoundDistances`], each distance following its law
    /// along the chain.
    DistanceLaws {
        /// The face the first law's distance runs along.
        face: Shape,
        /// The distances along `face`.
        on_face: RadiusLaw,
        /// The distances along the other face.
        on_other: RadiusLaw,
        /// The section between the two contacts.
        profile: RoundProfile,
    },
    /// A flat bevel: symmetric, two distances, or a distance and an angle.
    Chamfer(Chamfer),
}

impl From<Chamfer> for BlendSection {
    fn from(chamfer: Chamfer) -> Self {
        Self::Chamfer(chamfer)
    }
}

/// Which size a largest-size reading of a [`BlendRequest`] varies.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
#[non_exhaustive]
pub enum Vary {
    /// Every length of the request times one factor; angles, profiles and
    /// the shape of each law held. The reading is the factor: a round asked
    /// at radius `1.0` reads its largest radius.
    #[default]
    Scale,
    /// One station of the request's round law, the rest held. The reading
    /// is that station's radius.
    Law(LawStation),
    /// One station of the `on_face` law of a
    /// [`BlendSection::DistanceLaws`] section, the rest held.
    OnFace(LawStation),
    /// One station of its `on_other` law, the rest held.
    OnOther(LawStation),
}

/// Edges added by one builder call, under one section.
#[derive(Debug, Clone)]
struct Entry {
    edges: Vec<Shape>,
    section: BlendSection,
}

/// A request read as the call that builds it, with that call's arguments.
enum Lowered<'a> {
    /// Rounds of one radius.
    Rounds { edges: Vec<Shape>, radius: f64 },
    /// Rounds of several radii.
    RoundsWith(Vec<(Shape, f64)>),
    /// Bevels alone.
    Chamfers(Vec<(Shape, Chamfer)>),
    /// One round of two distances alone.
    Distances {
        edge: Shape,
        face: &'a Shape,
        on_face: f64,
        on_other: f64,
        profile: RoundProfile,
    },
    /// Constant sections of more than one kind.
    Mixed(Vec<(Shape, BlendSection)>),
    /// One chain under a round law.
    RoundLaw {
        chain: &'a [Shape],
        law: &'a RadiusLaw,
    },
    /// One chain under a pair of distance laws.
    DistanceLaws {
        chain: &'a [Shape],
        face: &'a Shape,
        on_face: &'a RadiusLaw,
        on_other: &'a RadiusLaw,
        profile: RoundProfile,
    },
}

impl Lowered<'_> {
    /// What the request asks, as a refusal names it.
    const fn what(&self) -> &'static str {
        match self {
            Self::Rounds { .. } => "rounds",
            Self::RoundsWith(_) => "rounds of several radii",
            Self::Chamfers(_) => "bevels",
            Self::Distances { .. } => "a round of two distances",
            Self::Mixed(_) => "blends of several kinds",
            Self::RoundLaw { .. } => "a round law",
            Self::DistanceLaws { .. } => "distance laws",
        }
    }
}

fn refused(text: String) -> OgeomError {
    ogeom_err!(Construction, "{text}")
}

/// `x` read back at the request's own measure: the call read sizes of the
/// measure `unit`.
fn per(x: Option<f64>, unit: f64) -> Option<f64> {
    x.map(|x| x / unit)
}

impl BlendRequest {
    /// A request of no blends, every option at its default.
    pub fn new() -> Self {
        Self::default()
    }

    /// Each edge rounded at `radius`.
    pub fn round(self, edges: impl IntoIterator<Item = Shape>, radius: f64) -> Self {
        self.chain(edges, BlendSection::Round(radius))
    }

    /// Each edge bevelled `distance` back along both faces.
    pub fn chamfer(self, edges: impl IntoIterator<Item = Shape>, distance: f64) -> Self {
        self.chain(edges, Chamfer::Symmetric(distance))
    }

    /// One edge with any section; a law on it is a chain of one edge.
    pub fn edge(self, edge: Shape, section: impl Into<BlendSection>) -> Self {
        self.chain([edge], section)
    }

    /// A chain under one section. A law runs along the whole chain, its
    /// parameter 0 at the chain's start and 1 at its end. A constant
    /// section on a chain is that section on each edge.
    pub fn chain(
        mut self,
        chain: impl IntoIterator<Item = Shape>,
        section: impl Into<BlendSection>,
    ) -> Self {
        self.entries.push(Entry {
            edges: chain.into_iter().collect(),
            section: section.into(),
        });
        self
    }

    /// How a vertex where rounds meet closes. Default
    /// [`FilletCorner::Setback`].
    pub const fn round_corner(mut self, corner: FilletCorner) -> Self {
        self.round_corner = corner;
        self
    }

    /// How a vertex where three or more bevels meet closes. Default
    /// [`ChamferCorner::Facet`].
    pub const fn chamfer_corner(mut self, corner: ChamferCorner) -> Self {
        self.chamfer_corner = corner;
        self
    }

    /// A vertex closed as a setback corner with these distances (ADR 0001,
    /// section 13, question 2): each round meeting there stops its setback
    /// short of the vertex, and one patch closes the corner between the
    /// ends, as [`round_vertex_setback`](crate::round_vertex_setback)
    /// builds it.
    pub fn setback(mut self, vertex: Shape, setbacks: Setbacks) -> Self {
        self.setbacks.push((vertex, setbacks));
        self
    }

    /// What a blend reaching other geometry does. Default: every behaviour
    /// on.
    pub const fn overflow(mut self, overflow: Overflow) -> Self {
        self.overflow = overflow;
        self
    }

    /// The request built on `solid`.
    ///
    /// | Request | Built as |
    /// |---|---|
    /// | rounds of one radius | rolling-ball rounds, each corner closed as [`round_corner`](Self::round_corner) says and each [`setback`](Self::setback) vertex as a setback corner; under overflow options, each overflow handled as [`Overflow`] says |
    /// | rounds of several radii | each edge at its own radius, the corners where radii differ closed by the engine |
    /// | bevels alone | each bevel at its own [`Chamfer`], corners closed as [`chamfer_corner`](Self::chamfer_corner) says |
    /// | one round of two distances | an elliptical or conic round, [`RoundProfile`], set back each distance on its face |
    /// | constant sections of several kinds | each edge under its own section, rounds and bevels meeting at shared corners |
    /// | one chain of a round law | a round whose radius follows the law along the whole chain |
    /// | one chain of distance laws | a round whose two distances follow their laws along the chain |
    ///
    /// A face standing on a trimmed surface is read on the surface under the
    /// trim. Where the request builds, each surface so read is left without
    /// its trim in `model`: the same points under the same parameters.
    ///
    /// A request with no edges is read by the kind of its first builder
    /// call (rounds where there is none) and is refused as that kind with
    /// no edge.
    ///
    /// # Errors
    ///
    /// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction)
    /// where no edge is given, a size is not positive or an edge is asked
    /// twice, and the build's own refusals where the geometry takes no
    /// such blend; and
    /// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction),
    /// by name, for a combination no call builds: a law with other blends
    /// or under rolling corners, setback corners with anything but rounds
    /// of one radius under the default overflow, rolling corners with
    /// anything but rounds of one radius, distance laws under overflow
    /// options.
    pub fn build(&self, model: &mut Model, solid: &Shape, tol: Tolerances) -> OgeomResult<Built> {
        if let Some(mut bare) = crate::trims::taken_off(model, solid)? {
            let built = self.build(&mut bare, solid, tol)?;
            *model = bare;
            return Ok(built);
        }
        // The routes a build tries run many booleans on the one solid, and
        // a route tried after another asks many of its sections again.
        // A route that met the cancel may give way to one that asks no
        // checkpoint after it, and still build.
        ogeom_core::progress::finished(ogeom_bool::sharing_sections(|| {
            let edges = self.asked_edges();
            let refused = match crate::engine::aside_after(solid, &edges, || {
                self.build_each(model, solid, tol)
            }) {
                Err(refused @ (OgeomError::Construction(_) | OgeomError::NotDone(_))) => refused,
                done => return done,
            };
            self.aside(model, solid, &edges, tol)?.ok_or(refused)
        }))
    }

    /// Every edge the request asks, in request order.
    fn asked_edges(&self) -> Vec<Shape> {
        self.entries
            .iter()
            .flat_map(|entry| entry.edges.iter().cloned())
            .collect()
    }

    /// The request built on a copy of `solid` with the features none of
    /// its edges stands on taken off, those features put back after
    /// (amendment "features standing apart"): what every reading of a
    /// request refused on the solid as given tries, so that each builds
    /// where the others do. `None` where that does not build.
    ///
    /// # Errors
    ///
    /// [`OgeomError::Cancelled`] where the work is cancelled; as reading
    /// the shapes.
    fn aside(
        &self,
        model: &mut Model,
        solid: &Shape,
        edges: &[Shape],
        tol: Tolerances,
    ) -> OgeomResult<Option<Built>> {
        crate::engine::features_aside(
            model,
            solid,
            edges,
            &mut |model, copy, images| {
                let Some(request) = self.on_images(images) else {
                    return Ok(None);
                };
                request.build_each(model, copy, tol).map(Some)
            },
            tol,
        )
    }

    /// This request on the images of its shapes; `None` where one has none.
    fn on_images(&self, images: &crate::engine::Images) -> Option<Self> {
        let face = |f: &Shape| images.of(f);
        let section = |section: &BlendSection| -> Option<BlendSection> {
            Some(match section {
                BlendSection::RoundDistances {
                    face: f,
                    on_face,
                    on_other,
                    profile,
                } => BlendSection::RoundDistances {
                    face: face(f)?,
                    on_face: *on_face,
                    on_other: *on_other,
                    profile: *profile,
                },
                BlendSection::DistanceLaws {
                    face: f,
                    on_face,
                    on_other,
                    profile,
                } => BlendSection::DistanceLaws {
                    face: face(f)?,
                    on_face: on_face.clone(),
                    on_other: on_other.clone(),
                    profile: *profile,
                },
                BlendSection::Chamfer(spec) => BlendSection::Chamfer(spec.on(face)?),
                other => other.clone(),
            })
        };
        let mut entries = Vec::with_capacity(self.entries.len());
        for entry in &self.entries {
            entries.push(Entry {
                edges: entry
                    .edges
                    .iter()
                    .map(|e| images.of(e))
                    .collect::<Option<_>>()?,
                section: section(&entry.section)?,
            });
        }
        let mut setbacks = Vec::with_capacity(self.setbacks.len());
        for (vertex, at) in &self.setbacks {
            setbacks.push((
                images.of(vertex)?,
                Setbacks {
                    per_edge: at
                        .per_edge
                        .iter()
                        .map(|(e, d)| Some((images.of(e)?, *d)))
                        .collect::<Option<_>>()?,
                    default: at.default,
                    continuity: at.continuity,
                },
            ));
        }
        Some(Self {
            entries,
            setbacks,
            ..self.clone()
        })
    }

    /// [`build`](Self::build), each boolean asking its own sections.
    fn build_each(&self, model: &mut Model, solid: &Shape, tol: Tolerances) -> OgeomResult<Built> {
        match self.without_seams(model, solid, tol)? {
            PastSeams::Unchanged => {}
            PastSeams::Nothing => return Ok(Built::new(solid.clone(), History::new())),
            PastSeams::Trimmed(trimmed) => return trimmed.build(model, solid, tol),
        }
        let lowered = self.lower()?;
        let what = lowered.what();
        let rolling = self.round_corner == FilletCorner::Rolling;
        let defaults = self.overflow == Overflow::default();
        if !self.setbacks.is_empty() && !matches!(lowered, Lowered::Rounds { .. }) {
            return Err(refused(format!(
                "setback corners at vertices on {what} are not built"
            )));
        }
        if rolling && !matches!(lowered, Lowered::Rounds { .. } | Lowered::Chamfers(_)) {
            return Err(refused(format!("rolling corners on {what} are not built")));
        }
        match lowered {
            Lowered::Rounds { edges, radius } => {
                if !self.setbacks.is_empty() {
                    if rolling {
                        return Err(refused(
                            "setback corners at vertices with rolling corners are not built".into(),
                        ));
                    }
                    if !defaults {
                        return Err(refused(
                            "setback corners at vertices under overflow options are not built"
                                .into(),
                        ));
                    }
                    return crate::setback::rounds_cornered(
                        model,
                        solid,
                        &edges,
                        radius,
                        &self.setbacks,
                        tol,
                    );
                }
                if rolling {
                    crate::fillet::rounds_corner(
                        model,
                        solid,
                        &edges,
                        radius,
                        FilletCorner::Rolling,
                        self.overflow,
                        tol,
                    )
                } else {
                    crate::fillet::rounds(model, solid, &edges, radius, self.overflow, tol)
                }
            }
            Lowered::RoundsWith(rounds) => {
                if defaults {
                    crate::fillet::rounds_with(model, solid, &rounds, tol)
                } else {
                    let pairs: Vec<(Shape, BlendSection)> = rounds
                        .into_iter()
                        .map(|(edge, radius)| (edge, BlendSection::Round(radius)))
                        .collect();
                    crate::blend::mixed(
                        model,
                        solid,
                        &pairs,
                        self.chamfer_corner,
                        self.overflow,
                        tol,
                    )
                }
            }
            Lowered::Chamfers(specs) => {
                if defaults && self.chamfer_corner == ChamferCorner::Facet {
                    crate::chamfer::bevels(model, solid, &specs, tol)
                } else {
                    crate::chamfer_overflow::bevels_overflow(
                        model,
                        solid,
                        &specs,
                        self.chamfer_corner,
                        self.overflow,
                        tol,
                    )
                }
            }
            Lowered::Distances {
                edge,
                face,
                on_face,
                on_other,
                profile,
            } => crate::asym::distance_round(
                model,
                solid,
                &edge,
                face,
                on_face,
                on_other,
                profile,
                self.overflow,
                tol,
            ),
            Lowered::Mixed(pairs) => crate::blend::mixed(
                model,
                solid,
                &pairs,
                self.chamfer_corner,
                self.overflow,
                tol,
            ),
            Lowered::RoundLaw { chain, law } => {
                crate::fillet::law_rounds(model, solid, chain, law, self.overflow, tol)
            }
            Lowered::DistanceLaws {
                chain,
                face,
                on_face,
                on_other,
                profile,
            } => {
                if !defaults {
                    return Err(refused(
                        "distance laws under overflow options are not built".into(),
                    ));
                }
                crate::asym_law::distance_law_rounds(
                    model, solid, chain, face, on_face, on_other, profile, tol,
                )
            }
        }
    }

    /// [`build`](Self::build), its refusal naming every refused edge, read
    /// in request order, so that the request without them builds (ADR 0001,
    /// amendment "checked blends under overflow"), for rounds of one radius
    /// and for bevels alone, under the request's corner and overflow.
    ///
    /// [`BlendRefusal::culprits`] names, beside that removal set, the edges
    /// the refusal's error describes, in request order: for an overlap, the
    /// two edges whose bands overlap. [`BlendRefusal`] reads them per
    /// refusal kind.
    ///
    /// # Errors
    ///
    /// The checked build's refusal; and, naming no edge, an
    /// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction)
    /// by name for any other request, or one with setback corners at
    /// vertices.
    pub fn build_checked(
        &self,
        model: &mut Model,
        solid: &Shape,
        tol: Tolerances,
    ) -> Result<Built, BlendRefusal> {
        if let Some(mut bare) =
            crate::trims::taken_off(model, solid).map_err(BlendRefusal::whole)?
        {
            let built = self.build_checked(&mut bare, solid, tol)?;
            *model = bare;
            return Ok(built);
        }
        let built = ogeom_bool::sharing_sections(|| {
            let edges = self.asked_edges();
            let refusal = match crate::engine::aside_after(solid, &edges, || {
                self.build_checked_each(model, solid, tol)
            }) {
                Err(refusal)
                    if matches!(
                        refusal.error,
                        OgeomError::Construction(_) | OgeomError::NotDone(_)
                    ) =>
                {
                    refusal
                }
                done => return done,
            };
            // As the build reads it: the features set aside.
            match self.aside(model, solid, &edges, tol) {
                Ok(Some(built)) => Ok(built),
                Ok(None) => Err(refusal),
                Err(e) => Err(BlendRefusal::whole(e)),
            }
        });
        match ogeom_core::progress::checkpoint() {
            Ok(()) => built,
            Err(cancelled) => Err(BlendRefusal::whole(cancelled)),
        }
    }

    /// [`build_checked`](Self::build_checked), each boolean asking its own
    /// sections.
    fn build_checked_each(
        &self,
        model: &mut Model,
        solid: &Shape,
        tol: Tolerances,
    ) -> Result<Built, BlendRefusal> {
        let whole = BlendRefusal::whole;
        match self.without_seams(model, solid, tol).map_err(whole)? {
            PastSeams::Unchanged => {}
            PastSeams::Nothing => return Ok(Built::new(solid.clone(), History::new())),
            PastSeams::Trimmed(trimmed) => return trimmed.build_checked(model, solid, tol),
        }
        let lowered = self.lower().map_err(whole)?;
        if !self.setbacks.is_empty() {
            return Err(whole(refused(
                "a checked reading with setback corners at vertices is not built".into(),
            )));
        }
        match lowered {
            Lowered::Rounds { edges, radius } => crate::blame::rounds_checked(
                model,
                solid,
                &edges,
                radius,
                self.round_corner,
                self.overflow,
                tol,
            ),
            Lowered::Chamfers(specs) => crate::blame::bevels_checked(
                model,
                solid,
                &specs,
                self.chamfer_corner,
                self.overflow,
                tol,
            ),
            other => Err(whole(refused(format!(
                "a checked reading of {} is not built",
                other.what()
            )))),
        }
    }

    /// [`build`](Self::build) of the largest subset that builds, with each
    /// refused edge's refusal, for rounds of one radius and for bevels
    /// alone, at the default options. The edges are taken in request order:
    /// an edge joins the built set when it builds together with the edges
    /// accepted so far, and is otherwise left sharp and reported, naming it
    /// and the accepted edges it collides with. The [`Built`] is the build
    /// on exactly the accepted edges.
    ///
    /// # Errors
    ///
    /// The build's own where no subset builds; and
    /// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction)
    /// by name for any other request, or one with an option other than its
    /// default.
    pub fn build_partial(
        &self,
        model: &mut Model,
        solid: &Shape,
        tol: Tolerances,
    ) -> OgeomResult<(Built, Vec<BlendRefusal>)> {
        if let Some(mut bare) = crate::trims::taken_off(model, solid)? {
            let built = self.build_partial(&mut bare, solid, tol)?;
            *model = bare;
            return Ok(built);
        }
        let edges = self.asked_edges();
        let partial = crate::engine::aside_after(solid, &edges, || {
            self.build_partial_each(model, solid, tol)
        });
        let refused = match partial {
            Ok((_, ref refusals)) if refusals.is_empty() => None,
            Ok(_) | Err(OgeomError::Construction(_) | OgeomError::NotDone(_)) => Some(()),
            Err(_) => None,
        };
        // An edge left sharp, or none built: the whole request as the build
        // reads it, the features set aside, before a subset.
        let partial = match refused {
            Some(()) => match self.aside(model, solid, &edges, tol)? {
                Some(built) => Ok((built, Vec::new())),
                None => partial,
            },
            None => partial,
        };
        ogeom_core::progress::checkpoint()?;
        partial
    }

    /// [`build_partial`](Self::build_partial) on the solid as given.
    fn build_partial_each(
        &self,
        model: &mut Model,
        solid: &Shape,
        tol: Tolerances,
    ) -> OgeomResult<(Built, Vec<BlendRefusal>)> {
        match self.without_seams(model, solid, tol)? {
            PastSeams::Unchanged => {}
            PastSeams::Nothing => {
                return Ok((Built::new(solid.clone(), History::new()), Vec::new()));
            }
            PastSeams::Trimmed(trimmed) => return trimmed.build_partial(model, solid, tol),
        }
        let lowered = self.lower()?;
        if !self.setbacks.is_empty() {
            return Err(refused(
                "a partial reading with setback corners at vertices is not built".into(),
            ));
        }
        if self.overflow != Overflow::default() {
            return Err(refused(
                "a partial reading under overflow options is not built".into(),
            ));
        }
        match lowered {
            Lowered::Rounds { edges, radius } => {
                if self.round_corner == FilletCorner::Rolling {
                    return Err(refused(
                        "a partial reading with rolling corners is not built".into(),
                    ));
                }
                crate::blame::rounds_partial(model, solid, &edges, radius, tol)
            }
            Lowered::Chamfers(specs) => {
                if self.chamfer_corner != ChamferCorner::Facet {
                    return Err(refused(
                        "a partial reading with point corners is not built".into(),
                    ));
                }
                crate::blame::bevels_partial(model, solid, &specs, tol)
            }
            other => Err(refused(format!(
                "a partial reading of {} is not built",
                other.what()
            ))),
        }
    }

    /// The largest size up to `up_to` at which the request builds, varying
    /// what `vary` names, with how it was confirmed. Every size is in the
    /// request's own measure: under [`Vary::Scale`] the factor on every
    /// length as asked, angles held (a round asked at radius 1 reads its
    /// radius, a bevel asked at distance 1 its distance, and a bevel of two
    /// distances the scale on both), and under a law station that
    /// station's value.
    ///
    /// The seat is read first, as [`seat`](Self::seat) reads it before its
    /// confirming build; then the request is built on a copy of the model,
    /// first at the seat reading (at `up_to` where the seat cannot be read) and
    /// a [`LIMIT_TOLERANCE`](crate::LIMIT_TOLERANCE) past it where it builds,
    /// or at it divided by `1 + LIMIT_TOLERANCE / 2` where it does not, then
    /// doubling or halving the size until one builds and one is refused, and
    /// bisecting between the largest size that built and the smallest refused
    /// until they stand within [`LIMIT_TOLERANCE`](crate::LIMIT_TOLERANCE) of
    /// each other. [`LIMIT_SAMPLES`](crate::LIMIT_SAMPLES) sizes evenly below
    /// the result, and as many spread geometrically from the refusal to
    /// `up_to`, are then probed: a refusal below moves the answer down to the
    /// boundary under it, a build above is reported as
    /// [`BlendLimit::builds_again`]. At most
    /// [`LIMIT_PROBES`](crate::LIMIT_PROBES) builds are probed.
    ///
    /// A reading where the seat brackets the limit costs `2 + 2 ·`
    /// [`LIMIT_SAMPLES`](crate::LIMIT_SAMPLES) builds of the request; one bisected from a factor of
    /// two costs about 14 more.
    ///
    /// Under a law the size is one value of the law, or the
    /// scale of all of them, and each probe builds the request under the whole law
    /// so set, over the whole chain. The seat is read at both ends of the edge
    /// and every sixteenth between: the largest size at which the law's
    /// measure at each station stays within that station's contact's reach.
    /// On a chain of several edges it is the constant round's seat held at
    /// every sixteenth of the chain.
    ///
    /// # Errors
    ///
    /// The reading's own refusals; and
    /// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction)
    /// by name for a request no reading takes: rounds of several radii,
    /// blends of several kinds, setback corners at vertices, bevels whose
    /// measures differ, a law station of a request with no such law.
    pub fn limit(
        &self,
        model: &Model,
        solid: &Shape,
        vary: Vary,
        up_to: f64,
        tol: Tolerances,
    ) -> OgeomResult<BlendLimit> {
        let bare = crate::trims::taken_off(model, solid)?;
        let model = bare.as_ref().unwrap_or(model);
        self.reading(vary, |sizing, unit| {
            let aside_seat = || {
                Ok(self
                    .aside_seat(model, solid, vary, up_to, tol)?
                    .map(|seat| seat * unit))
            };
            let limit =
                crate::limit::limit_of(model, solid, sizing, up_to * unit, aside_seat, tol)?;
            Ok(BlendLimit {
                size: per(limit.size, unit),
                refused: per(limit.refused, unit),
                builds_again: per(limit.builds_again, unit),
                seat: per(limit.seat, unit),
                probes: limit.probes,
            })
        })
    }

    /// [`limit`](Self::limit)'s size alone.
    ///
    /// # Errors
    ///
    /// As [`limit`](Self::limit).
    pub fn largest(
        &self,
        model: &Model,
        solid: &Shape,
        vary: Vary,
        up_to: f64,
        tol: Tolerances,
    ) -> OgeomResult<Option<f64>> {
        Ok(self.limit(model, solid, vary, up_to, tol)?.size)
    }

    /// The seat as it is read, not confirmed by a build: the size where a
    /// contact of the blend first leaves its face, at most `up_to`, in the
    /// request's own measure; `None` where no size above the confusion
    /// distance stays seated. Where the solid as given refuses the reading,
    /// it is read on a copy with the features none of the request's edges
    /// stands on set aside, as [`seat`](Self::seat) reads it there.
    ///
    /// This is a reading, not a size that builds. It follows each contact
    /// from a few stations of its edge, so a feature inside a seat face
    /// between them, or a corner that does not close, goes unseen, and the
    /// request may be refused at it or well below it. It builds nothing,
    /// so it is quick enough to ask while a size is being dragged: a
    /// geometric reading of the edges' faces, plus setting the features
    /// aside where the solid refuses it. [`seat`](Self::seat) is this
    /// reading confirmed by a build.
    ///
    /// # Errors
    ///
    /// As [`limit`](Self::limit) refuses a request it cannot read.
    pub fn seat_reading(
        &self,
        model: &Model,
        solid: &Shape,
        vary: Vary,
        up_to: f64,
        tol: Tolerances,
    ) -> OgeomResult<Option<f64>> {
        let bare = crate::trims::taken_off(model, solid)?;
        let model = bare.as_ref().unwrap_or(model);
        let refused = match self.reading(vary, |sizing, unit| {
            Ok(per(
                crate::limit::seat_of(model, solid, sizing, up_to * unit, tol)?,
                unit,
            ))
        }) {
            Err(refused @ (OgeomError::Construction(_) | OgeomError::NotDone(_))) => refused,
            done => return done,
        };
        match self.aside_reading(model, solid, vary, up_to, tol)? {
            Some(seat) => Ok(Some(seat)),
            None => Err(refused),
        }
    }

    /// The seat [`limit`](Self::limit) starts from, confirmed by a build:
    /// the size where a contact of the blend first leaves its face, at most
    /// `up_to`, in the request's own measure, answered where the request
    /// builds at it, asked as [`limit`](Self::limit)'s probes ask it (on the
    /// solid, or with the features none of its edges stands on set aside and
    /// put back), or else that size divided by `1 + LIMIT_TOLERANCE / 2`
    /// ([`LIMIT_TOLERANCE`](crate::LIMIT_TOLERANCE)) where the request
    /// builds there (a contact reaching exactly its face's far side
    /// leaves no face between). `None` where no size above the confusion
    /// distance stays seated. Where the solid as given refuses the reading,
    /// it is read as the build reads a refused request, on a copy with
    /// those features set aside (amendment "features standing apart"), and
    /// confirmed the same way; otherwise the refusal on the solid stands.
    /// [`limit`](Self::limit) reports the same seat in
    /// [`BlendLimit::seat`].
    ///
    /// The reading follows each contact from a few points of its edge, so
    /// a request can be refused below it for a reason it does not see (a
    /// feature inside a seat face between those points, a corner that does
    /// not close).
    ///
    /// Cost: the reading ([`seat_reading`](Self::seat_reading)), then a
    /// build of the request at the seat; where that is refused, a second
    /// build just below it; where both are refused, both are spent and the
    /// seat is refused. A refused build is commonly the dearest: it tries
    /// each of the engine's routes, then again with the features set aside,
    /// before it gives up. On a plate of 150 to 300 faces, most of them
    /// holes, a confirmed seat took from under a second to a few seconds
    /// and a refused one from tens of seconds to minutes; ask
    /// [`seat_reading`](Self::seat_reading) where a size is wanted at once.
    ///
    /// # Errors
    ///
    /// As [`limit`](Self::limit); and
    /// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction)
    /// by name where the request builds neither at the seat read nor just
    /// below it: [`limit`](Self::limit) then reads the largest size that
    /// does.
    pub fn seat(
        &self,
        model: &Model,
        solid: &Shape,
        vary: Vary,
        up_to: f64,
        tol: Tolerances,
    ) -> OgeomResult<Option<f64>> {
        let bare = crate::trims::taken_off(model, solid)?;
        let model = bare.as_ref().unwrap_or(model);
        crate::engine::sharing_aside(model, solid, || {
            self.seat_shared(model, solid, vary, up_to, tol)
        })
    }

    /// [`seat`](Self::seat) inside its [`crate::engine::sharing_aside`]
    /// scope.
    fn seat_shared(
        &self,
        model: &Model,
        solid: &Shape,
        vary: Vary,
        up_to: f64,
        tol: Tolerances,
    ) -> OgeomResult<Option<f64>> {
        let read = self.reading(vary, |sizing, unit| {
            let Some(seat) = crate::limit::seat_of(model, solid, sizing, up_to * unit, tol)? else {
                return Ok(None);
            };
            let confirmed = crate::limit::confirmed_seat(model, solid, sizing, seat, tol)?;
            Ok(Some((seat / unit, per(confirmed, unit))))
        });
        let refused = match read {
            Ok(None) => return Ok(None),
            Ok(Some((_, Some(confirmed)))) => return Ok(Some(confirmed)),
            Ok(Some((seat, None))) => {
                return Err(refused(format!(
                    "the seat {seat} read for {} builds neither there nor just below; its \
                     limit reads the largest size that does",
                    self.lower()?.what()
                )));
            }
            Err(refused @ (OgeomError::Construction(_) | OgeomError::NotDone(_))) => refused,
            Err(e) => return Err(e),
        };
        match self.aside_seat(model, solid, vary, up_to, tol)? {
            Some(seat) => Ok(Some(seat)),
            None => Err(refused),
        }
    }

    /// The seat read on a copy of `solid` with the features none of the
    /// request's edges stands on set aside, in the request's own measure,
    /// confirmed on `solid` itself as [`seat`](Self::seat) confirms it (on
    /// the solid, or with the features set aside and put back); `None`
    /// where the copy cannot be made, its seat is refused or holds no size,
    /// or the request builds neither at it nor just below.
    ///
    /// # Errors
    ///
    /// [`OgeomError::Cancelled`] where the work is cancelled; as reading
    /// the shapes.
    fn aside_seat(
        &self,
        model: &Model,
        solid: &Shape,
        vary: Vary,
        up_to: f64,
        tol: Tolerances,
    ) -> OgeomResult<Option<f64>> {
        let Some(seat) = self.aside_reading(model, solid, vary, up_to, tol)? else {
            return Ok(None);
        };
        match self.reading(vary, |sizing, unit| {
            Ok(per(
                crate::limit::confirmed_seat(model, solid, sizing, seat * unit, tol)?,
                unit,
            ))
        }) {
            Ok(confirmed) => Ok(confirmed),
            Err(OgeomError::Construction(_) | OgeomError::NotDone(_)) => Ok(None),
            Err(e) => Err(e),
        }
    }

    /// The seat read on a copy of `solid` with the features none of the
    /// request's edges stands on set aside, in the request's own measure,
    /// unconfirmed; `None` where the copy cannot be made or its seat is
    /// refused or holds no size.
    ///
    /// # Errors
    ///
    /// [`OgeomError::Cancelled`] where the work is cancelled; as reading
    /// the shapes.
    fn aside_reading(
        &self,
        model: &Model,
        solid: &Shape,
        vary: Vary,
        up_to: f64,
        tol: Tolerances,
    ) -> OgeomResult<Option<f64>> {
        let edges = self.asked_edges();
        let Some(aside) = crate::engine::shared_set_aside(model, solid, &edges, tol)? else {
            return Ok(None);
        };
        let Some(request) = self.on_images(&aside.images) else {
            return Ok(None);
        };
        match request.reading(vary, |sizing, unit| {
            Ok(per(
                crate::limit::seat_of(&aside.model, &aside.copy.shape, sizing, up_to * unit, tol)?,
                unit,
            ))
        }) {
            Ok(seat) => Ok(seat),
            Err(OgeomError::Construction(_) | OgeomError::NotDone(_)) => Ok(None),
            Err(e) => Err(e),
        }
    }

    /// The request read as the [`BlendSizing`] its reading takes, and the
    /// request's measure in that sizing's: the sizing reads `unit` where the
    /// request is at a factor of one.
    fn reading<R>(
        &self,
        vary: Vary,
        then: impl FnOnce(&BlendSizing<'_>, f64) -> OgeomResult<R>,
    ) -> OgeomResult<R> {
        let lowered = self.lower()?;
        let what = lowered.what();
        let rolling = self.round_corner == FilletCorner::Rolling;
        let defaults = self.overflow == Overflow::default();
        if !self.setbacks.is_empty() {
            return Err(refused(format!(
                "a reading of {what} with setback corners at vertices is not read"
            )));
        }
        let scale_only = || -> OgeomResult<()> {
            if vary == Vary::Scale {
                Ok(())
            } else {
                Err(refused(format!(
                    "a law reading of {what}, a request with no law, is not read"
                )))
            }
        };
        let no_rolling = || -> OgeomResult<()> {
            if rolling {
                Err(refused(format!(
                    "a reading of {what} with rolling corners is not read"
                )))
            } else {
                Ok(())
            }
        };
        match lowered {
            Lowered::Rounds { edges, radius } => {
                scale_only()?;
                let sizing = match (rolling, defaults) {
                    (_, true) => BlendSizing::Rounds {
                        edges: &edges,
                        corner: self.round_corner,
                    },
                    (false, false) => BlendSizing::RoundsOverflow {
                        edges: &edges,
                        overflow: self.overflow,
                    },
                    (true, false) => BlendSizing::RoundsCornerOverflow {
                        edges: &edges,
                        corner: self.round_corner,
                        overflow: self.overflow,
                    },
                };
                then(&sizing, usable(radius, "rounds of radius")?)
            }
            Lowered::Chamfers(specs) => {
                scale_only()?;
                let unit = bevel_measure(&specs)?;
                if let ([(edge, spec)], true) = (specs.as_slice(), defaults) {
                    then(
                        &BlendSizing::Chamfer {
                            edge,
                            spec,
                            corner: self.chamfer_corner,
                        },
                        unit,
                    )
                } else {
                    then(
                        &BlendSizing::Chamfers {
                            specs: &specs,
                            corner: self.chamfer_corner,
                            overflow: self.overflow,
                        },
                        unit,
                    )
                }
            }
            Lowered::Distances {
                edge,
                face,
                on_face,
                on_other,
                profile,
            } => {
                scale_only()?;
                no_rolling()?;
                let sizing = if defaults {
                    BlendSizing::RoundDistances {
                        edge: &edge,
                        face,
                        on_face,
                        on_other,
                        profile,
                    }
                } else {
                    BlendSizing::RoundDistancesOverflow {
                        edge: &edge,
                        face,
                        on_face,
                        on_other,
                        profile,
                        overflow: self.overflow,
                    }
                };
                then(&sizing, 1.0)
            }
            Lowered::RoundLaw { chain, law } => {
                no_rolling()?;
                let size = match vary {
                    Vary::Scale => LawSize::Scale,
                    Vary::Law(at) => LawSize::At(at),
                    Vary::OnFace(_) | Vary::OnOther(_) => {
                        return Err(refused(
                            "a distance-law reading of a round law is not read".into(),
                        ));
                    }
                };
                let sizing = if defaults {
                    BlendSizing::RoundLaw { chain, law, size }
                } else {
                    BlendSizing::RoundLawOverflow {
                        chain,
                        law,
                        size,
                        overflow: self.overflow,
                    }
                };
                then(&sizing, 1.0)
            }
            Lowered::DistanceLaws {
                chain,
                face,
                on_face,
                on_other,
                profile,
            } => {
                no_rolling()?;
                if !defaults {
                    return Err(refused(
                        "a reading of distance laws under overflow options is not read".into(),
                    ));
                }
                let [edge] = chain else {
                    return Err(refused(format!(
                        "a reading of distance laws over a chain of {} edges is not read",
                        chain.len()
                    )));
                };
                let size = match vary {
                    Vary::Scale => DistanceLawSize::Scale,
                    Vary::OnFace(at) => DistanceLawSize::OnFace(at),
                    Vary::OnOther(at) => DistanceLawSize::OnOther(at),
                    Vary::Law(_) => {
                        return Err(refused(
                            "a round-law reading of distance laws is not read".into(),
                        ));
                    }
                };
                then(
                    &BlendSizing::DistanceLaws {
                        edge,
                        face,
                        on_face,
                        on_other,
                        profile,
                        size,
                    },
                    1.0,
                )
            }
            Lowered::RoundsWith(_) | Lowered::Mixed(_) => {
                Err(refused(format!("a reading of {what} is not read")))
            }
        }
    }

    /// The request as the call that builds it. A request with no edges
    /// takes the kind of its first builder call, rounds where there is
    /// none, so the call refuses it by its own text.
    fn lower(&self) -> OgeomResult<Lowered<'_>> {
        let asked: Vec<&Entry> = self
            .entries
            .iter()
            .filter(|e| !e.edges.is_empty())
            .collect();
        if asked.is_empty() {
            return Ok(match self.entries.first() {
                None => Lowered::Rounds {
                    edges: Vec::new(),
                    radius: 1.0,
                },
                Some(entry) => lowered_alone(entry, Vec::new())?,
            });
        }
        let laws = asked.iter().filter(|e| is_law(&e.section)).count();
        if laws > 0 {
            let [entry] = asked.as_slice() else {
                return Err(refused(
                    "a law with other blends in one request is not built".into(),
                ));
            };
            return lowered_alone(entry, Vec::new());
        }
        let pairs: Vec<(Shape, &BlendSection)> = asked
            .iter()
            .flat_map(|e| e.edges.iter().map(|edge| (edge.clone(), &e.section)))
            .collect();
        let radius = |s: &BlendSection| match s {
            BlendSection::Round(r) => Some(*r),
            _ => None,
        };
        if let Some(first) = radius(pairs[0].1)
            && pairs.iter().all(|(_, s)| radius(s).is_some())
        {
            // Bit for bit as well, so that rounds of one radius that is not
            // a number are still rounds of one radius.
            if pairs.iter().all(|(_, s)| {
                radius(s).is_some_and(|r| r == first || r.to_bits() == first.to_bits())
            }) {
                return Ok(Lowered::Rounds {
                    edges: pairs.into_iter().map(|(e, _)| e).collect(),
                    radius: first,
                });
            }
            return Ok(Lowered::RoundsWith(
                pairs
                    .into_iter()
                    .map(|(e, s)| (e, radius(s).unwrap_or(first)))
                    .collect(),
            ));
        }
        if pairs
            .iter()
            .all(|(_, s)| matches!(s, BlendSection::Chamfer(_)))
        {
            return Ok(Lowered::Chamfers(
                pairs
                    .into_iter()
                    .filter_map(|(e, s)| match s {
                        BlendSection::Chamfer(c) => Some((e, c.clone())),
                        _ => None,
                    })
                    .collect(),
            ));
        }
        if let [(edge, BlendSection::RoundDistances { .. })] = pairs.as_slice() {
            return lowered_alone(asked[0], vec![edge.clone()]);
        }
        Ok(Lowered::Mixed(
            pairs.into_iter().map(|(e, s)| (e, s.clone())).collect(),
        ))
    }
}

const fn is_law(section: &BlendSection) -> bool {
    matches!(
        section,
        BlendSection::RoundLaw(_) | BlendSection::DistanceLaws { .. }
    )
}

/// `entry` alone in its request, its edges `edges` where its section is
/// constant (none for a request of no edges, its one edge for a round of
/// two distances), its chain as given under a law.
fn lowered_alone(entry: &Entry, edges: Vec<Shape>) -> OgeomResult<Lowered<'_>> {
    Ok(match &entry.section {
        BlendSection::Round(radius) => Lowered::Rounds {
            edges,
            radius: *radius,
        },
        BlendSection::Chamfer(c) => {
            Lowered::Chamfers(edges.into_iter().map(|e| (e, c.clone())).collect())
        }
        BlendSection::RoundDistances {
            face,
            on_face,
            on_other,
            profile,
        } => match edges.into_iter().next() {
            Some(edge) => Lowered::Distances {
                edge,
                face,
                on_face: *on_face,
                on_other: *on_other,
                profile: *profile,
            },
            None => {
                return Err(refused(
                    "a round of two distances on no edge rounds nothing".into(),
                ));
            }
        },
        BlendSection::RoundLaw(law) => Lowered::RoundLaw {
            chain: &entry.edges,
            law,
        },
        BlendSection::DistanceLaws {
            face,
            on_face,
            on_other,
            profile,
        } => Lowered::DistanceLaws {
            chain: &entry.edges,
            face,
            on_face,
            on_other,
            profile: *profile,
        },
    })
}

/// `measure` where it is a length a scale reading can multiply.
fn usable(measure: f64, what: &str) -> OgeomResult<f64> {
    if measure.is_finite() && measure > 0.0 {
        Ok(measure)
    } else {
        Err(refused(format!(
            "a scale reading of {what} {measure} reads nothing"
        )))
    }
}

/// The measure every bevel's reading scales from: the distance of a
/// symmetric or angle bevel, one for two distances (the reading scales
/// both). Bevels of different measures share no such unit.
fn bevel_measure(specs: &[(Shape, Chamfer)]) -> OgeomResult<f64> {
    let measure = |c: &Chamfer| match c {
        Chamfer::Symmetric(d) | Chamfer::Angle { distance: d, .. } => *d,
        Chamfer::Distances { .. } => 1.0,
    };
    let Some((_, first)) = specs.first() else {
        return Ok(1.0);
    };
    let unit = measure(first);
    if specs.iter().any(|(_, c)| measure(c) != unit) {
        return Err(refused(
            "a scale reading of bevels of different measures is not read".into(),
        ));
    }
    usable(unit, "bevels of measure")
}

/// A request read past its seams.
enum PastSeams {
    /// No edge asked is a seam.
    Unchanged,
    /// Every edge asked is a seam: nothing to blend.
    Nothing,
    /// The request without its seams.
    Trimmed(BlendRequest),
}

impl BlendRequest {
    /// The request without the edges of constant sections that have no
    /// corner to blend ([`corner_of`]). A chain under a law keeps every
    /// edge, a law reading the chain whole. An edge its faces are tangent
    /// along is dropped only beside an edge with a corner: named alone, it
    /// asks for the blend it bounds to be taken larger.
    fn without_seams(
        &self,
        model: &Model,
        solid: &Shape,
        tol: Tolerances,
    ) -> OgeomResult<PastSeams> {
        let mut trimmed = self.clone();
        let constant = |entry: &Entry| {
            !matches!(
                entry.section,
                BlendSection::RoundLaw(_) | BlendSection::DistanceLaws { .. }
            )
        };
        let mut corners = Vec::with_capacity(trimmed.entries.len());
        for entry in &trimmed.entries {
            let mut read = Vec::with_capacity(entry.edges.len());
            if constant(entry) {
                for edge in &entry.edges {
                    read.push(corner_of(model, solid, edge, tol)?);
                }
            }
            corners.push(read);
        }
        let cornered = corners.iter().flatten().any(|c| *c == Corner::Turns);
        let mut dropped = false;
        for (entry, read) in trimmed.entries.iter_mut().zip(&corners) {
            if !constant(entry) {
                continue;
            }
            let mut kept = Vec::with_capacity(entry.edges.len());
            for (edge, corner) in entry.edges.iter().zip(read) {
                let drop = match corner {
                    Corner::Turns => false,
                    Corner::Tangent => cornered,
                    Corner::None => true,
                };
                if drop {
                    dropped = true;
                } else {
                    kept.push(edge.clone());
                }
            }
            entry.edges = kept;
        }
        if !dropped {
            return Ok(PastSeams::Unchanged);
        }
        trimmed.entries.retain(|entry| !entry.edges.is_empty());
        Ok(if trimmed.entries.is_empty() {
            PastSeams::Nothing
        } else {
            PastSeams::Trimmed(trimmed)
        })
    }
}

/// What corner an edge has to blend.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Corner {
    /// Its faces meet at an angle somewhere along it.
    Turns,
    /// Its two faces stay tangent from end to end: a drill's wall running
    /// into a slot's flat side, or a round's own boundary.
    Tangent,
    /// None at all: a degenerate edge (a sphere's pole), a face's own seam
    /// (a cylinder's seam line, the face on both sides), or a seam between
    /// two faces of one shell on one surface facing one way (a fuse's split
    /// where coplanar faces meet).
    None,
}

/// The corner `edge` of `solid` has to blend. An edge tangent only
/// somewhere along it has a corner elsewhere.
fn corner_of(model: &Model, solid: &Shape, edge: &Shape, tol: Tolerances) -> OgeomResult<Corner> {
    use ogeom_topo::{Filter, ShapeType, ancestors_of, explore};
    let Some(data) = model.node(edge).and_then(|n| n.data().as_edge()) else {
        return Ok(Corner::Turns);
    };
    if data.degenerate || data.curve3d().is_none() {
        return Ok(Corner::None);
    }
    let faces = ancestors_of(model, solid, edge, ShapeType::Face)?;
    match faces.as_slice() {
        [one] => {
            let uses = explore(model, one, Filter::OfType(ShapeType::Edge))?
                .iter()
                .filter(|e| e.node() == edge.node())
                .count();
            Ok(if uses == 2 {
                Corner::None
            } else {
                Corner::Turns
            })
        }
        [a, b] if a.node() == b.node() => Ok(Corner::None),
        [a, b] => Ok(if crate::engine::is_seam(model, solid, edge, tol)? {
            Corner::None
        } else if tangent_all_along(model, [a, b], edge, tol)? {
            Corner::Tangent
        } else {
            Corner::Turns
        }),
        _ => Ok(Corner::Turns),
    }
}

/// A crease turning by less than this many radians has no corner: a round
/// of a metre's radius on it would be a micron wide.
const NO_TURN: f64 = 1e-6;

/// Whether the two faces' outward normals agree, to within [`NO_TURN`], at
/// both ends and seven points between of `edge`.
fn tangent_all_along(
    model: &Model,
    faces: [&Shape; 2],
    edge: &Shape,
    tol: Tolerances,
) -> OgeomResult<bool> {
    use ogeom_geom::Curve3d as _;
    let Some((curve, (lo, hi))) = ogeom_algo::placed_edge_curve(model, edge, tol)? else {
        return Ok(false);
    };
    for k in 0..=8 {
        let at = curve.point_at(lo + (hi - lo) * f64::from(k) / 8.0, tol)?;
        let (Some(na), Some(nb)) = (
            outward_normal(model, faces[0], at, tol)?,
            outward_normal(model, faces[1], at, tol)?,
        ) else {
            return Ok(false);
        };
        if na.dot(nb) <= 0.0 || na.cross(nb).magnitude() > NO_TURN {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The outward normal of `face` at its surface's point nearest `at`;
/// `None` where that point is not on the surface or the normal is not
/// defined there.
fn outward_normal(
    model: &Model,
    face: &Shape,
    at: ogeom_math::Point,
    tol: Tolerances,
) -> OgeomResult<Option<ogeom_math::Vector>> {
    use ogeom_geom::Surface as _;
    let Some(ogeom_topo::NodeData::Face(data)) = model.node(face).map(ogeom_topo::TShape::data)
    else {
        return Ok(None);
    };
    let Some(surface) = model.geometry().surface(data.surface) else {
        return Ok(None);
    };
    let placement = face.transform(model.datums())?;
    let local = placement.inverse()?.apply(at);
    let foot = ogeom_algo::project_on_surface(surface, local, 17, tol)?;
    if foot.distance > tol.confusion() * 1e2 {
        return Ok(None);
    }
    let Ok(normal) = surface.normal_at(foot.parameters.0, foot.parameters.1, tol) else {
        return Ok(None);
    };
    let mut normal = placement.apply_vector(normal.vector());
    if face.orientation() == ogeom_topo::Orientation::Reversed {
        normal = -normal;
    }
    Ok(Some(normal / normal.magnitude()))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]
    use super::*;
    use ogeom_geom::Curve3d as _;
    use ogeom_math::{Direction, Frame, Point};
    use ogeom_topo::{ShapeType, explore_unique};

    const T: Tolerances = Tolerances::millimetres();

    /// A 20 x 20 x 10 box with a hole of radius 1.5 along z whose wall
    /// stands 0.02 from the front face under the top front edge, with that
    /// edge and the front face.
    fn holed_box() -> (Model, Shape, Shape, Shape) {
        let mut m = Model::new();
        let frame = |o: Point| Frame::new(o, Direction::Z, Direction::X, T).unwrap();
        let block = ogeom_algo::make_box(&mut m, frame(Point::ORIGIN), (20.0, 20.0, 10.0), T)
            .unwrap()
            .shape;
        let drum =
            ogeom_algo::make_cylinder(&mut m, frame(Point::new(10.0, 1.52, -1.0)), 1.5, 12.0, T)
                .unwrap()
                .shape;
        let holed = ogeom_bool::cut(&mut m, &block, &drum, T).unwrap().shape;
        let edge = explore_unique(&m, &holed, ShapeType::Edge)
            .unwrap()
            .into_iter()
            .find(|e| {
                ogeom_algo::placed_edge_curve(&m, e, T)
                    .unwrap()
                    .is_some_and(|(c, (a, b))| {
                        let p = c.point_at(f64::midpoint(a, b), T).unwrap();
                        p.y.abs() < 1e-9 && (p.z - 10.0).abs() < 1e-9
                    })
            })
            .unwrap();
        let front = explore_unique(&m, &holed, ShapeType::Face)
            .unwrap()
            .into_iter()
            .find(|f| {
                let b = ogeom_algo::shape_bounds(&m, f, T).unwrap();
                b.low().unwrap().y.abs() < 1e-6 && b.high().unwrap().y.abs() < 1e-6
            })
            .unwrap();
        (m, holed, edge, front)
    }

    /// The top face is a strip 0.02 wide between the edge and the hole,
    /// too thin for the seat reading on the solid, which refuses. With the
    /// hole set aside the bevel 1000 times as far down the front as along
    /// the top reads the whole 8 asked, its leg on the top 0.008, short of
    /// the hole; the bevel builds there with the hole put back, so that
    /// seat is the answer.
    #[test]
    fn a_seat_read_with_the_hole_set_aside_answers_where_it_builds() {
        let (m, holed, edge, front) = holed_box();
        let request = BlendRequest::new().edge(
            edge,
            Chamfer::Distances {
                face: front,
                on_face: 1.0,
                on_other: 1e-3,
            },
        );
        let direct = request.reading(Vary::Scale, |sizing, unit| {
            crate::limit::seat_of(&m, &holed, sizing, 8.0 * unit, T)
        });
        assert!(
            matches!(direct, Err(OgeomError::Construction(_))),
            "{direct:?}"
        );
        let aside = request.aside_seat(&m, &holed, Vary::Scale, 8.0, T).unwrap();
        assert_eq!(aside, Some(8.0));
        assert_eq!(
            request.seat(&m, &holed, Vary::Scale, 8.0, T).unwrap(),
            Some(8.0)
        );
    }
}
