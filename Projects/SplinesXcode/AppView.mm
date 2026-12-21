
#import "../../Splines/DeduplicatePoints.h"
#import "../../Splines/SplineCubicC2.h"
#import "../../Splines/SplineCubicG2.h"
#import "../../Splines/SplineHobby.h"
#import "../../Splines/SplineKappa.h"
#import "../../Splines/SplineQuarticC3.h"
#import "../../Splines/SplineQuinticC4.h"
#import "../../Splines/SplineS9.h"
#import "AppView.h"


static constexpr U32 SplineCount = 2U;
static constexpr U32 MaximumKnotCount = 16U;

static constexpr double HobbyOmega = 1.0;

static constexpr double CubicTolerance = 0.1;

static constexpr double SplineWidth = 2.0;
static constexpr double KnotRadius = 5.0;
static constexpr double KnotGrabRadius = 10.0;

static constexpr double BezierPointRadius = 3.0;
static constexpr double BezierArmWidth = 1.0;
static constexpr double BezierArmAlpha = 0.3;

static constexpr double ControlMargin = 20.0;
static constexpr double ControlSpacing = 8.0;
static constexpr double ControlPairSpacing = 32.0;
static constexpr double ControlRowHeight = 60.0;
static constexpr double SegmentLabelPadding = 8.0;
static constexpr double PresetsButtonWidthScale = 1.15;


enum class SplineType {
    S9,
    CubicC2,
    CubicG2,
    Hobby,
    Kappa,
    QuarticC3,
    QuinticC4
};


struct SplineTypeName final {
    const char *Name;
    SplineType Type;
};


static constexpr SplineTypeName SplineTypeNames[] = {
    { "S9", SplineType::S9 },
    { "Cubic C²", SplineType::CubicC2 },
    { "Cubic G²", SplineType::CubicG2 },
    { "Hobby", SplineType::Hobby },
    { "Kappa", SplineType::Kappa },
    { "Quartic C³", SplineType::QuarticC3 },
    { "Quintic C⁴", SplineType::QuinticC4 }
};


static constexpr U32 SplineTypeNameCount =
    U32(sizeof(SplineTypeNames) / sizeof(SplineTypeNames[0]));


// Knot positions are relative to the center of the view, with the Y axis
// pointing down. One unit is half of the shorter side of the area between
// the control rows.
static constexpr FloatPoint LoopsKnots[] = {
    FloatPoint(-0.90,  0.46),
    FloatPoint(-0.59,  0.35),
    FloatPoint(-0.77, -0.35),
    FloatPoint(-0.84,  0.11),
    FloatPoint(-0.14,  0.15),
    FloatPoint( 0.08, -0.54),
    FloatPoint(-0.22, -0.19),
    FloatPoint( 0.35,  0.22),
    FloatPoint( 0.90, -0.25),
    FloatPoint( 0.46, -0.10),
    FloatPoint( 0.73,  0.54)
};


static constexpr FloatPoint SquareKnots[] = {
    FloatPoint(-0.70, -0.70),
    FloatPoint( 0.70, -0.70),
    FloatPoint( 0.70,  0.70),
    FloatPoint(-0.70,  0.70)
};


static constexpr FloatPoint RectangleKnots[] = {
    FloatPoint(-0.90, -0.35),
    FloatPoint( 0.90, -0.35),
    FloatPoint( 0.90,  0.35),
    FloatPoint(-0.90,  0.35)
};


static constexpr FloatPoint StarKnots[] = {
    FloatPoint( 0.00, -0.90),
    FloatPoint( 0.24, -0.32),
    FloatPoint( 0.86, -0.28),
    FloatPoint( 0.38,  0.12),
    FloatPoint( 0.53,  0.73),
    FloatPoint( 0.00,  0.40),
    FloatPoint(-0.53,  0.73),
    FloatPoint(-0.38,  0.12),
    FloatPoint(-0.86, -0.28),
    FloatPoint(-0.24, -0.32)
};


static constexpr FloatPoint ZigzagKnots[] = {
    FloatPoint(-0.90,  0.40),
    FloatPoint(-0.60, -0.40),
    FloatPoint(-0.30,  0.40),
    FloatPoint( 0.00, -0.40),
    FloatPoint( 0.30,  0.40),
    FloatPoint( 0.60, -0.40),
    FloatPoint( 0.90,  0.40)
};


static constexpr FloatPoint SpiralKnots[] = {
    FloatPoint( 0.00, -0.12),
    FloatPoint( 0.19, -0.03),
    FloatPoint( 0.07,  0.25),
    FloatPoint(-0.30,  0.14),
    FloatPoint(-0.22, -0.34),
    FloatPoint( 0.36, -0.31),
    FloatPoint( 0.41,  0.36),
    FloatPoint(-0.33,  0.52),
    FloatPoint(-0.63, -0.29),
    FloatPoint( 0.21, -0.73),
    FloatPoint( 0.82,  0.12),
    FloatPoint( 0.00,  0.90)
};


struct Preset final {
    const char *Name;
    const FloatPoint *Knots;
    U32 KnotCount;
};


template <U32 N>
static constexpr Preset MakePreset(const char *const name,
    const FloatPoint (&knots)[N])
{
    // The open Kappa spline needs the most knots of all solvers.
    STATIC_ASSERT(N >= 4U);
    STATIC_ASSERT(N <= MaximumKnotCount);

    return Preset {
        name,
        knots,
        N
    };
}


static constexpr Preset Presets[] = {
    MakePreset("Loops", LoopsKnots),
    MakePreset("Square", SquareKnots),
    MakePreset("Rectangle", RectangleKnots),
    MakePreset("Star", StarKnots),
    MakePreset("Zigzag", ZigzagKnots),
    MakePreset("Spiral", SpiralKnots)
};


static constexpr U32 PresetCount = U32(sizeof(Presets) / sizeof(Presets[0]));


struct ViewData final {
    FloatPoint Knots[MaximumKnotCount];
    U32 KnotCount = 0U;
    FloatPoint Center;
    FloatPoint HalfSize;
    double Scale = 1;

    void SetupCoordinateSystem(const double width, const double height);

    void SetKnots(const Preset &preset);

    void MoveKnot(const U32 index, const FloatPoint point);

    bool TryFindKnot(const FloatPoint point, U32 &index) const;

    FloatPoint MapKnot(const FloatPoint knot) const;
};


void ViewData::SetupCoordinateSystem(const double width, const double height)
{
    Center = FloatPoint(width / 2.0, height / 2.0);

    // Knots stay between the control rows.
    HalfSize = FloatPoint(
        Max((width / 2.0) - ControlMargin, 1.0),
        Max((height / 2.0) - ControlRowHeight, 1.0));

    Scale = Min(HalfSize.X, HalfSize.Y);
}


void ViewData::SetKnots(const Preset &preset)
{
    KnotCount = preset.KnotCount;

    for (U32 i = 0U; i < KnotCount; i++) {
        Knots[i] = preset.Knots[i];
    }
}


void ViewData::MoveKnot(const U32 index, const FloatPoint point)
{
    ASSERT(index < KnotCount);

    const FloatPoint p(
        Clamp(point.X, Center.X - HalfSize.X, Center.X + HalfSize.X),
        Clamp(point.Y, Center.Y - HalfSize.Y, Center.Y + HalfSize.Y));

    Knots[index] = (p - Center) / Scale;
}


bool ViewData::TryFindKnot(const FloatPoint point, U32 &index) const
{
    double distance = Square(KnotGrabRadius);
    bool found = false;

    // Later knots are drawn on top, so they win when knots overlap.
    for (U32 i = 0U; i < KnotCount; i++) {
        const double d = MapKnot(Knots[i]).DistanceToSquared(point);

        if (d <= distance) {
            distance = d;
            index = i;
            found = true;
        }
    }

    return found;
}


FloatPoint ViewData::MapKnot(const FloatPoint knot) const
{
    return Center + (knot * Scale);
}


static NSPoint ToNSPoint(const FloatPoint p)
{
    return NSMakePoint(p.X, p.Y);
}


template <typename T>
static void StrokeCurves(const CurveArray<T> &curves, const bool isClosed)
{
    static constexpr U32 Degree = CurveArray<T>::Degree;

    const U32 curveCount = curves.GetCurveCount();

    if (curveCount < 1U) {
        return;
    }

    NSBezierPath *path = NSBezierPath.bezierPath;

    path.lineWidth = SplineWidth;
    path.lineCapStyle = NSLineCapStyleRound;
    path.lineJoinStyle = NSLineJoinStyleRound;

    [path moveToPoint:ToNSPoint(curves.GetPointAtIndex(0U))];

    for (U32 i = 0U; i < curveCount; i++) {
        const U32 index = i * Degree;
        const NSPoint p1 = ToNSPoint(curves.GetPointAtIndex(index + 1U));
        const NSPoint p2 = ToNSPoint(curves.GetPointAtIndex(index + 2U));

        if (Degree == 3U) {
            [path curveToPoint:ToNSPoint(curves.GetPointAtIndex(index + 3U))
                controlPoint1:p1
                controlPoint2:p2];
        } else {
            [path curveToPoint:p2 controlPoint:p1];
        }
    }

    if (isClosed) {
        [path closePath];
    }

    [path stroke];
}


template <typename T>
static void DrawBezierPoints(const CurveArray<T> &curves)
{
    static constexpr U32 Degree = CurveArray<T>::Degree;

    const U32 curveCount = curves.GetCurveCount();

    if (curveCount < 1U) {
        return;
    }

    NSBezierPath *arms = NSBezierPath.bezierPath;
    NSBezierPath *dots = NSBezierPath.bezierPath;

    arms.lineWidth = BezierArmWidth;

    for (U32 i = 0U; i < curveCount; i++) {
        const U32 start = i * Degree;
        const U32 end = start + Degree;

        [arms moveToPoint:ToNSPoint(curves.GetPointAtIndex(start))];
        [arms lineToPoint:ToNSPoint(curves.GetPointAtIndex(start + 1U))];
        [arms moveToPoint:ToNSPoint(curves.GetPointAtIndex(end))];
        [arms lineToPoint:ToNSPoint(curves.GetPointAtIndex(end - 1U))];
    }

    for (U32 i = 0U; i <= curveCount; i++) {
        const FloatPoint p = curves.GetPointAtIndex(i * Degree);
        const NSRect r = NSMakeRect(p.X - BezierPointRadius,
            p.Y - BezierPointRadius, BezierPointRadius * 2.0,
            BezierPointRadius * 2.0);

        [dots appendBezierPathWithOvalInRect:r];
    }

    [[NSColor.magentaColor colorWithAlphaComponent:BezierArmAlpha] setStroke];
    [arms stroke];

    [NSColor.magentaColor setFill];
    [dots fill];
}


static void SolveSpline(const SplineType type, const bool isCyclic,
    const U32 count, const FloatPoint *const knots,
    CurveArray<CubicCurve> &cubics, CurveArray<QuadraticCurve> &quadratics)
{
    ASSERT(count <= MaximumKnotCount);

    FloatPoint points[MaximumKnotCount];

    // Solvers need consecutive knots to be distinct.
    U32 n = DeduplicatePoints(count, knots, points);

    if (isCyclic and n > 1U and
        points[n - 1U].DistanceToSquared(points[0]) <=
        DuplicatePointMaximumSquaredDistance)
    {
        n--;
    }

    if (n < 3U) {
        return;
    }

    switch (type) {
        case SplineType::S9: {
            if (isCyclic) {
                S9SolveCyclic(n, points, S9CubicApproximationError, cubics);
            } else {
                S9SolveAcyclic(n, points, S9CubicApproximationError, cubics);
            }

            break;
        }

        case SplineType::CubicC2: {
            if (isCyclic) {
                SolveCubicC2Cyclic(n, points, cubics);
            } else {
                SolveCubicC2Acyclic(n, points, cubics);
            }

            break;
        }

        case SplineType::CubicG2: {
            if (isCyclic) {
                SolveCubicG2Cyclic(n, points, cubics);
            } else {
                SolveCubicG2Acyclic(n, points, cubics);
            }

            break;
        }

        case SplineType::Hobby: {
            if (isCyclic) {
                SolveHobbyCyclic(n, points, cubics);
            } else {
                SolveHobbyAcyclic(n, points, cubics, HobbyOmega);
            }

            break;
        }

        case SplineType::Kappa: {
            if (isCyclic) {
                SolveKappaCyclic(points, n, quadratics);
            } else {
                SolveKappaAcyclic(points, n, quadratics);
            }

            break;
        }

        case SplineType::QuarticC3: {
            if (isCyclic) {
                SolveQuarticC3Cyclic(n, points, cubics, CubicTolerance);
            } else {
                SolveQuarticC3Acyclic(n, points, cubics, CubicTolerance);
            }

            break;
        }

        case SplineType::QuinticC4: {
            if (isCyclic) {
                SolveQuinticC4Cyclic(n, points, cubics, CubicTolerance);
            } else {
                SolveQuinticC4Acyclic(n, points, cubics, CubicTolerance);
            }

            break;
        }
    }
}


@implementation AppView {
    NSSwitch *mSwitches[SplineCount];
    NSPopUpButton *mPopUps[SplineCount];
    NSSwitch *mBeziersSwitch;
    NSSegmentedControl *mCyclicControl;
    NSPopUpButton *mPresetsButton;

    ViewData mViewData;
}


- (instancetype)initWithFrame:(NSRect)bounds {
    self = [super initWithFrame:bounds];

    // Splines are drawn in fixed colors on white background.
    self.appearance = [NSAppearance appearanceNamed:NSAppearanceNameAqua];

    NSLayoutXAxisAnchor *anchor = self.leadingAnchor;
    double spacing = ControlMargin;

    for (U32 i = 0U; i < SplineCount; i++) {
        mSwitches[i] = [NSSwitch new];
        mSwitches[i].target = self;
        mSwitches[i].action = @selector(updateSplines:);

        mPopUps[i] = [[NSPopUpButton alloc] initWithFrame:NSZeroRect
            pullsDown:NO];
        mPopUps[i].target = self;
        mPopUps[i].action = @selector(updateSplines:);

        for (U32 j = 0U; j < SplineTypeNameCount; j++) {
            [mPopUps[i] addItemWithTitle:@(SplineTypeNames[j].Name)];
        }

        [mPopUps[i] selectItemAtIndex:i];

        [self addControl:mSwitches[i]];
        [self addControl:mPopUps[i]];

        [NSLayoutConstraint activateConstraints:@[
            [mSwitches[i].leadingAnchor constraintEqualToAnchor:anchor
                constant:spacing],
            [mSwitches[i].centerYAnchor constraintEqualToAnchor:self.topAnchor
                constant:ControlRowHeight / 2.0],
            [mPopUps[i].leadingAnchor
                constraintEqualToAnchor:mSwitches[i].trailingAnchor
                constant:ControlSpacing],
            [mPopUps[i].centerYAnchor
                constraintEqualToAnchor:mSwitches[i].centerYAnchor]
        ]];

        // The next pair goes after a longer gap.
        anchor = mPopUps[i].trailingAnchor;
        spacing = ControlPairSpacing;
    }

    mSwitches[0].state = NSControlStateValueOn;

    mBeziersSwitch = [NSSwitch new];
    mBeziersSwitch.target = self;
    mBeziersSwitch.action = @selector(updateSplines:);

    NSTextField *beziersLabel = [NSTextField
        labelWithString:@"Display cubic Béziers"];

    [self addControl:mBeziersSwitch];
    [self addControl:beziersLabel];

    [NSLayoutConstraint activateConstraints:@[
        [mBeziersSwitch.leadingAnchor constraintEqualToAnchor:anchor
            constant:spacing],
        [mBeziersSwitch.centerYAnchor
            constraintEqualToAnchor:mSwitches[0].centerYAnchor],
        [beziersLabel.leadingAnchor
            constraintEqualToAnchor:mBeziersSwitch.trailingAnchor
            constant:ControlSpacing],
        [beziersLabel.centerYAnchor
            constraintEqualToAnchor:mBeziersSwitch.centerYAnchor],

        // Keeps the window from becoming narrower than the top row.
        [beziersLabel.trailingAnchor
            constraintLessThanOrEqualToAnchor:self.trailingAnchor
            constant:-ControlMargin]
    ]];

    mCyclicControl = [NSSegmentedControl
        segmentedControlWithLabels:@[ @"Cyclic", @"Acyclic" ]
        trackingMode:NSSegmentSwitchTrackingSelectOne
        target:self
        action:@selector(updateSplines:)];
    mCyclicControl.selectedSegment = 1;

    mPresetsButton = [[NSPopUpButton alloc] initWithFrame:NSZeroRect
        pullsDown:YES];
    mPresetsButton.target = self;
    mPresetsButton.action = @selector(selectPreset:);

    // The first item of a pull down button is its title.
    [mPresetsButton addItemWithTitle:@"Presets"];

    for (U32 i = 0U; i < PresetCount; i++) {
        [mPresetsButton addItemWithTitle:@(Presets[i].Name)];
    }

    [self addControl:mCyclicControl];
    [self addControl:mPresetsButton];

    // Segments share extra width equally, it ends up on both sides of labels.
    const double cyclicControlWidth =
        mCyclicControl.intrinsicContentSize.width +
        (SegmentLabelPadding * 2.0 * double(mCyclicControl.segmentCount));

    // Rounded so that the button stays on whole points.
    const double presetsButtonWidth = round(
        mPresetsButton.intrinsicContentSize.width * PresetsButtonWidthScale);

    [NSLayoutConstraint activateConstraints:@[
        [mCyclicControl.leadingAnchor constraintEqualToAnchor:self.leadingAnchor
            constant:ControlMargin],
        [mCyclicControl.centerYAnchor constraintEqualToAnchor:self.bottomAnchor
            constant:-ControlRowHeight / 2.0],
        [mCyclicControl.widthAnchor
            constraintEqualToConstant:cyclicControlWidth],
        [mPresetsButton.trailingAnchor
            constraintEqualToAnchor:self.trailingAnchor
            constant:-ControlMargin],
        [mPresetsButton.centerYAnchor
            constraintEqualToAnchor:mCyclicControl.centerYAnchor],
        [mPresetsButton.widthAnchor
            constraintEqualToConstant:presetsButtonWidth]
    ]];

    mViewData.SetKnots(Presets[0]);
    mViewData.SetupCoordinateSystem(bounds.size.width, bounds.size.height);

    [self updateSplines:nil];

    return self;
}


- (void)addControl:(NSView *)control {
    control.translatesAutoresizingMaskIntoConstraints = NO;

    [self addSubview:control];
}


- (void)updateSplines:(id)sender {
    for (U32 i = 0U; i < SplineCount; i++) {
        mPopUps[i].enabled = mSwitches[i].state == NSControlStateValueOn;
    }

    [self setNeedsDisplay:YES];
}


- (void)selectPreset:(id)sender {
    const NSInteger index = mPresetsButton.indexOfSelectedItem;

    // Item at index zero is the title.
    if (index > 0) {
        mViewData.SetKnots(Presets[index - 1]);

        [self setNeedsDisplay:YES];
    }
}


- (void)setFrameSize:(NSSize)newSize {
    [super setFrameSize:newSize];

    mViewData.SetupCoordinateSystem(newSize.width, newSize.height);

    [self setNeedsDisplay:YES];
}


- (BOOL)isFlipped {
    return YES;
}


- (void)drawRect:(NSRect)dirtyRect {
    [[NSColor colorWithSRGBRed:0.949 green:0.949 blue:0.949 alpha:1] setFill];

    NSRectFill(self.bounds);

    FloatPoint points[MaximumKnotCount];

    for (U32 i = 0U; i < mViewData.KnotCount; i++) {
        points[i] = mViewData.MapKnot(mViewData.Knots[i]);
    }

    NSColor *const colors[SplineCount] = {
        NSColor.blackColor, NSColor.systemBlueColor
    };

    const bool isCyclic = mCyclicControl.selectedSegment == 0;

    CurveArray<CubicCurve> cubics[SplineCount];
    CurveArray<QuadraticCurve> quadratics[SplineCount];

    for (U32 i = 0U; i < SplineCount; i++) {
        if (mSwitches[i].state == NSControlStateValueOn) {
            const NSInteger index = mPopUps[i].indexOfSelectedItem;

            SolveSpline(SplineTypeNames[index].Type, isCyclic,
                mViewData.KnotCount, points, cubics[i], quadratics[i]);

            [colors[i] setStroke];

            StrokeCurves(cubics[i], isCyclic);
            StrokeCurves(quadratics[i], isCyclic);
        }
    }

    [NSColor.blackColor setFill];

    for (U32 i = 0U; i < mViewData.KnotCount; i++) {
        const NSRect r = NSMakeRect(points[i].X - KnotRadius,
            points[i].Y - KnotRadius, KnotRadius * 2.0, KnotRadius * 2.0);

        [[NSBezierPath bezierPathWithOvalInRect:r] fill];
    }

    if (mBeziersSwitch.state == NSControlStateValueOn) {
        for (U32 i = 0U; i < SplineCount; i++) {
            DrawBezierPoints(cubics[i]);
            DrawBezierPoints(quadratics[i]);
        }
    }
}


- (void)mouseDown:(NSEvent *)event {
    const NSPoint p = [self convertPoint:event.locationInWindow fromView:nil];
    const FloatPoint from(p.x, p.y);

    U32 index = 0U;

    if (!mViewData.TryFindKnot(from, index)) {
        return;
    }

    // Keeps the knot from jumping to the pointer when dragging starts.
    const FloatPoint offset = mViewData.MapKnot(mViewData.Knots[index]) - from;

    while (NSEvent *e = [NSApp
        nextEventMatchingMask:NSEventMaskLeftMouseUp | NSEventMaskLeftMouseDragged
        untilDate:NSDate.distantFuture
        inMode:NSEventTrackingRunLoopMode
        dequeue:YES])
    {
        if (e.type == NSEventTypeLeftMouseUp) {
            break;
        }

        const NSPoint to = [self convertPoint:e.locationInWindow fromView:nil];

        mViewData.MoveKnot(index, FloatPoint(to.x, to.y) + offset);

        [self setNeedsDisplay:YES];
    }
}


@end
