"""
Geodesic calculation module
"""

from math import (
    asin,
    atan,
    atan2,
    cos,
    degrees,
    log,
    log2,
    pi,
    radians,
    sin,
    sqrt,
    tan,
)

from pyBADA import constants as const
from pyBADA import conversions as conv
from pyBADA.aircraft import Bada


class GeodesicCommon:
    @classmethod
    def requiredSlope(cls, waypoint_init, waypoint_final):
        """Calculate the climb/descent slope [deg] and horizontal distance [m]
        between two WGS84 waypoints with pressure altitude [ft]."""
        dist = cls.distance(
            waypoint_init["latitude"],
            waypoint_init["longitude"],
            waypoint_final["latitude"],
            waypoint_final["longitude"],
        )
        if dist == 0:
            raise ValueError("Waypoints must be distinct (distance = 0)")

        delta_h = conv.ft2m(
            waypoint_final["altitude"] - waypoint_init["altitude"]
        )
        slope = degrees(atan(delta_h / dist))
        return slope, dist

    @staticmethod
    def finalAltitudeApplyingSlopeForDistance(
        altitude: float, slope: float, distance: float
    ) -> float:
        """Calculate final pressure altitude [ft] after applying a constant
        slope [deg] over a horizontal distance [NM]."""
        horizontal_m = conv.nm2m(distance)
        delta_h_ft = conv.m2ft(tan(radians(slope)) * horizontal_m)
        return altitude + delta_h_ft

    @classmethod
    def destinationPointApplyingSlopeForDistance(
        cls, waypoint_init: dict, slope: float, distance: float, bearing: float
    ) -> dict:
        """Calculate destination waypoint after traveling a horizontal distance
        [NM] on a bearing [deg] with a constant slope [deg]."""
        horizontal_dist_m = conv.nm2m(distance)

        dest_lat, dest_lon = cls.destinationPoint(
            waypoint_init["latitude"],
            waypoint_init["longitude"],
            horizontal_dist_m,
            bearing,
        )
        final_alt_ft = cls.finalAltitudeApplyingSlopeForDistance(
            waypoint_init["altitude"], slope, distance
        )

        return {
            "latitude": dest_lat,
            "longitude": dest_lon,
            "altitude": final_alt_ft,
        }


class Haversine(GeodesicCommon):
    """Geodesic calculations on a spherical earth."""

    def __init__(self):
        pass

    @staticmethod
    def distance(LAT_init, LON_init, LAT_final, LON_final):
        """Great-circle distance between two points [m]."""
        phi_init = radians(LAT_init)
        phi_final = radians(LAT_final)
        delta_phi = phi_final - phi_init
        delta_lambda = radians(LON_final) - radians(LON_init)

        a = sin(delta_phi / 2) ** 2 + cos(phi_init) * cos(phi_final) * (
            sin(delta_lambda / 2) ** 2
        )
        c = 2 * atan2(sqrt(a), sqrt(1 - a))
        return const.AVG_EARTH_RADIUS_KM * 1000 * c

    @staticmethod
    def destinationPoint(LAT_init, LON_init, distance, bearing):
        """Destination (lat, lon) [deg] given start, distance [m], bearing [deg]."""
        delta = distance / (const.AVG_EARTH_RADIUS_KM * 1000)
        theta = radians(bearing)
        phi_init = radians(LAT_init)
        lambda_init = radians(LON_init)

        sinPhi_final = sin(phi_init) * cos(delta) + cos(phi_init) * sin(
            delta
        ) * cos(theta)
        phi_final = asin(sinPhi_final)
        y = sin(theta) * sin(delta) * cos(phi_init)
        x = cos(delta) - sin(phi_init) * sinPhi_final
        lambda_final = lambda_init + atan2(y, x)

        return (degrees(phi_final), degrees(lambda_final))

    @staticmethod
    def bearing(LAT_init, LON_init, LAT_final, LON_final):
        """Initial bearing between two points [deg, 0-360]."""
        lat1 = radians(LAT_init)
        lat2 = radians(LAT_final)
        dlon = radians(LON_final) - radians(LON_init)

        bearing = atan2(
            sin(dlon) * cos(lat2),
            cos(lat1) * sin(lat2) - sin(lat1) * cos(lat2) * cos(dlon),
        )
        return (degrees(bearing) + 360) % 360


class Vincenty(GeodesicCommon):
    """Vincenty geodesic calculations on the WGS-84 ellipsoid."""

    @staticmethod
    def distance_bearing(LAT_init, LON_init, LAT_final, LON_final):
        """Geodesic distance [m], initial bearing [deg], and final bearing [deg]."""
        LON2 = radians(LON_final)
        LON1 = radians(LON_init)
        LAT2 = radians(LAT_final)
        LAT1 = radians(LAT_init)

        L = LON2 - LON1
        tanU1 = (1 - const.f) * tan(LAT1)
        cosU1 = 1 / sqrt(1 + tanU1 * tanU1)
        sinU1 = tanU1 * cosU1
        tanU2 = (1 - const.f) * tan(LAT2)
        cosU2 = 1 / sqrt(1 + tanU2 * tanU2)
        sinU2 = tanU2 * cosU2

        antipodal = abs(L) > pi / 2 or abs(LAT2 - LAT1) > pi / 2

        lambd = L
        lambd_new = 0.0
        iterations = 0
        while iterations == 0 or (
            abs(lambd - lambd_new) > 1e-12 and iterations < 1000
        ):
            iterations += 1
            sinlambda = sin(lambd)
            coslambda = cos(lambd)
            sinSqsigma = (cosU2 * sinlambda) ** 2 + (
                cosU1 * sinU2 - sinU1 * cosU2 * coslambda
            ) ** 2
            sinsigma = sqrt(sinSqsigma)
            cossigma = sinU1 * sinU2 + cosU1 * cosU2 * coslambda
            sigma = atan2(sinsigma, cossigma)
            sinalpha = cosU1 * cosU2 * sinlambda / sinsigma
            cosSqalpha = 1 - sinalpha * sinalpha

            if cosSqalpha != 0.0:
                cos2sigmam = cossigma - 2 * sinU1 * sinU2 / cosSqalpha
            else:
                cos2sigmam = 0.0

            C = (
                const.f
                / 16
                * cosSqalpha
                * (4 + const.f * (4 - 3 * cosSqalpha))
            )
            lambd_new = lambd
            lambd = L + (1 - C) * const.f * sinalpha * (
                sigma
                + C
                * sinsigma
                * (
                    cos2sigmam
                    + C * cossigma * (-1 + 2 * cos2sigmam * cos2sigmam)
                )
            )

            iterationcheck = abs(lambd) - pi if antipodal else abs(lambd)
            if iterationcheck > pi:
                return [None, None, None]

        if iterations >= 1000:
            return [None, None, None]

        uSq = cosSqalpha * (const.a**2 - const.b**2) / (const.b**2)
        A = 1 + uSq / 16384 * (4096 + uSq * (-768 + uSq * (320 - 175 * uSq)))
        B = uSq / 1024 * (256 + uSq * (-128 + uSq * (74 - 47 * uSq)))
        deltaSigma = (
            B
            * sinsigma
            * (
                cos2sigmam
                + B
                / 4
                * (
                    cossigma * (-1 + 2 * cos2sigmam * cos2sigmam)
                    - B
                    / 6
                    * cos2sigmam
                    * (-3 + 4 * sinsigma * sinsigma)
                    * (-3 + 4 * cos2sigmam * cos2sigmam)
                )
            )
        )

        s = const.b * A * (sigma - deltaSigma)
        alpha1 = (
            degrees(
                atan2(
                    cosU2 * sinlambda,
                    cosU1 * sinU2 - sinU1 * cosU2 * coslambda,
                )
            )
            + 360
        ) % 360
        alpha2 = (
            degrees(
                atan2(
                    cosU1 * sinlambda,
                    -sinU1 * cosU2 + cosU1 * sinU2 * coslambda,
                )
            )
            + 360
        ) % 360

        return (s, alpha1, alpha2)

    @staticmethod
    def distance(LAT_init, LON_init, LAT_final, LON_final):
        """Geodesic distance between two points [m]."""
        return Vincenty.distance_bearing(
            LAT_init, LON_init, LAT_final, LON_final
        )[0]

    @staticmethod
    def bearing_initial(LAT_init, LON_init, LAT_final, LON_final):
        """Initial bearing (forward azimuth) [deg]."""
        return Vincenty.distance_bearing(
            LAT_init, LON_init, LAT_final, LON_final
        )[1]

    @staticmethod
    def bearing_final(LAT_init, LON_init, LAT_final, LON_final):
        """Final bearing (reverse azimuth) [deg]."""
        return Vincenty.distance_bearing(
            LAT_init, LON_init, LAT_final, LON_final
        )[2]

    @staticmethod
    def destinationPoint_finalBearing(LAT_init, LON_init, distance, bearing):
        """Destination (lat, lon) [deg] and final bearing [deg]."""
        LON1 = radians(LON_init)
        LAT1 = radians(LAT_init)

        sinalpha1 = sin(radians(bearing))
        cosalpha1 = cos(radians(bearing))

        tanU1 = (1 - const.f) * tan(LAT1)
        cosU1 = 1 / sqrt(1 + tanU1 * tanU1)
        sinU1 = tanU1 * cosU1

        sigma1 = atan2(tanU1, cosalpha1)
        sinalpha = cosU1 * sinalpha1
        cosSqalpha = 1 - sinalpha * sinalpha
        uSq = cosSqalpha * (const.a**2 - const.b**2) / (const.b**2)
        A = 1 + uSq / 16384 * (4096 + uSq * (-768 + uSq * (320 - 175 * uSq)))
        B = uSq / 1024 * (256 + uSq * (-128 + uSq * (74 - 47 * uSq)))

        sigma = distance / (const.b * A)
        sigma_new = 0.0
        iterations = 0
        while iterations == 0 or (
            abs(sigma - sigma_new) > 1e-12 and iterations < 1000
        ):
            iterations += 1
            cos2sigmam = cos(2 * sigma1 + sigma)
            sinsigma = sin(sigma)
            cossigma = cos(sigma)
            deltaSigma = (
                B
                * sinsigma
                * (
                    cos2sigmam
                    + B
                    / 4
                    * (
                        cossigma * (-1 + 2 * cos2sigmam * cos2sigmam)
                        - B
                        / 6
                        * cos2sigmam
                        * (-3 + 4 * sinsigma * sinsigma)
                        * (-3 + 4 * cos2sigmam * cos2sigmam)
                    )
                )
            )
            sigma_new = sigma
            sigma = distance / (const.b * A) + deltaSigma

        if iterations >= 1000:
            return [None, None, None]

        x = sinU1 * sinsigma - cosU1 * cossigma * cosalpha1
        LAT2 = atan2(
            sinU1 * cossigma + cosU1 * sinsigma * cosalpha1,
            (1 - const.f) * sqrt(sinalpha * sinalpha + x * x),
        )
        lambd = atan2(
            sinsigma * sinalpha1,
            cosU1 * cossigma - sinU1 * sinsigma * cosalpha1,
        )
        C = const.f / 16 * cosSqalpha * (4 + const.f * (4 - 3 * cosSqalpha))
        L = lambd - (1 - C) * const.f * sinalpha * (
            sigma
            + C
            * sinsigma
            * (cos2sigmam + C * cossigma * (-1 + 2 * cos2sigmam * cos2sigmam))
        )
        LON2 = LON1 + L
        finalBearing = (degrees(atan2(sinalpha, -x)) + 360) % 360

        return (degrees(LAT2), degrees(LON2), finalBearing)

    @staticmethod
    def destinationPoint(LAT_init, LON_init, distance, bearing):
        """Destination (lat, lon) [deg] given start, distance [m], bearing [deg]."""
        dest = Vincenty.destinationPoint_finalBearing(
            LAT_init, LON_init, distance, bearing
        )
        return (dest[0], dest[1])


class RhumbLine(GeodesicCommon):
    """Rhumb line (loxodrome) geodesic calculations."""

    @staticmethod
    def simple_project(latitiude: float) -> float:
        """Mercator projection of latitude [rad]."""
        return tan(pi / 4 + latitiude / 2)

    @staticmethod
    def distance(LAT_init, LON_init, LAT_final, LON_final) -> float:
        """Rhumbline distance between two points [m]."""
        lat_a = radians(LAT_init)
        lon_a = radians(LON_init)
        lat_b = radians(LAT_final)
        lon_b = radians(LON_final)

        delta_phi = lat_b - lat_a
        delta_psi = log(
            RhumbLine.simple_project(lat_b) / RhumbLine.simple_project(lat_a)
        )
        delta_lambda = lon_b - lon_a

        q = delta_phi / delta_psi if abs(delta_psi) > 10e-12 else cos(lat_a)

        if abs(delta_lambda) > pi:
            delta_lambda = (
                -(2 * pi - delta_lambda)
                if delta_lambda > 0
                else 2 * pi + delta_lambda
            )

        dist = (
            sqrt(delta_phi * delta_phi + q * q * delta_lambda * delta_lambda)
            * const.AVG_EARTH_RADIUS_KM
        )
        return dist * 1000

    @staticmethod
    def bearing(LAT_init, LON_init, LAT_final, LON_final) -> float:
        """Rhumbline bearing from initial to final point [deg]."""
        lat_a = radians(LAT_init)
        lon_a = radians(LON_init)
        lat_b = radians(LAT_final)
        lon_b = radians(LON_final)

        delta_psi = log(
            RhumbLine.simple_project(lat_b) / RhumbLine.simple_project(lat_a)
        )
        delta_lambda = lon_b - lon_a

        if abs(delta_lambda) > pi:
            delta_lambda = (
                -(2 * pi - delta_lambda)
                if delta_lambda > 0
                else 2 * pi + delta_lambda
            )

        return degrees(atan2(delta_lambda, delta_psi)) % 360

    @staticmethod
    def destinationPoint(LAT_init, LON_init, bearing, distance) -> tuple:
        """Destination (lat, lon) [deg] along a rhumbline."""
        lat_a = radians(LAT_init)
        lon_a = radians(LON_init)
        theta = radians(bearing)
        delta = (distance / 1000) / const.AVG_EARTH_RADIUS_KM
        delta_phi = delta * cos(theta)
        lat_b = lat_a + delta_phi
        delta_psi = log(
            RhumbLine.simple_project(lat_b) / RhumbLine.simple_project(lat_a)
        )

        q = delta_phi / delta_psi if abs(delta_psi) > 10e-12 else cos(lat_a)
        lon_b = lon_a + delta * sin(theta) / q

        if abs(lat_b) > pi / 2:
            lat_b = pi - lat_b if lat_b > 0 else -pi - lat_b

        lat_b = degrees(lat_b)
        lon_b = (540 + degrees(lon_b)) % 360 - 180
        return (lat_b, lon_b)

    @staticmethod
    def loxodromic_mid_point(
        LAT_init, LON_init, LAT_final, LON_final
    ) -> tuple:
        """Midpoint (lat, lon) [deg] along a rhumbline."""
        lat_a = radians(LAT_init)
        lon_a = radians(LON_init)
        lat_b = radians(LAT_final)
        lon_b = radians(LON_final)

        if abs(lon_b - lon_a) > pi:
            lon_a += 2 * pi

        lat_mid = (lat_a + lat_b) / 2
        f1 = RhumbLine.simple_project(lat_a)
        f2 = RhumbLine.simple_project(lat_b)
        f3 = RhumbLine.simple_project(lat_mid)

        if abs(f2 - f1) < 1e-6:
            lon_mid = (lon_a + lon_b) / 2
        else:
            lon_mid = (
                (lon_b - lon_a) * log(f3) + lon_a * log(f2) - lon_b * log(f1)
            ) / log(f2 / f1)

        lat_mid = degrees(lat_mid)
        lon_mid = (540 + degrees(lon_mid)) % 360 - 180
        return lat_mid, lon_mid

    @staticmethod
    def loxodromic_power_interpolation(
        LAT_init, LON_init, LAT_final, LON_final, n_points: int
    ) -> list:
        """Generates n_points (2^k - 1) intermediate points along a rhumbline."""
        n_points = int(n_points)
        if not log2(n_points + 1).is_integer():
            print(
                "N_Points must be an power of 2 minus 1 Number! e.g. 1,3,7,15,..."
            )
            return []

        lmp = RhumbLine.loxodromic_mid_point

        def solution(a, b, idx):
            if idx == 1:
                return lmp(a[0], a[1], b[0], b[1])
            mid = lmp(a[0], a[1], b[0], b[1])
            return (
                solution(a, mid, (idx - 1) / 2),
                mid,
                solution(mid, b, (idx - 1) / 2),
            )

        points = solution(
            (LAT_init, LON_init), (LAT_final, LON_final), n_points
        )

        if len(points) == 2:
            return [points]
        return list(points)


class Turn:
    """Geodesic turn calculations."""

    @staticmethod
    def destinationPoint_finalBearing(
        LAT_init,
        LON_init,
        bearingInit,
        TAS,
        rateOfTurn,
        timeOfTurn,
        directionOfTurn,
        centerPoint=None,
    ):
        """Destination (lat, lon) [deg] and final bearing [deg] after a turn."""
        arcLength = rateOfTurn * timeOfTurn

        if TAS == 0:
            if directionOfTurn == "RIGHT":
                bearing_final = (bearingInit + arcLength) % 360
            elif directionOfTurn == "LEFT":
                bearing_final = (bearingInit - arcLength) % 360
            else:
                raise ValueError(
                    f"Unknown directionOfTurn: {directionOfTurn}"
                )
            return (LAT_init, LON_init, bearing_final)

        bankAngle = Bada.bankAngle(rateOfTurn=rateOfTurn, v=TAS)
        turnRadius = Bada.turnRadius_bankAngle(v=TAS, ba=bankAngle)

        if directionOfTurn == "RIGHT":
            centerAngle = bearingInit + 90
            newAngle = (centerAngle + arcLength + 180) % 360
            bearing_final = (bearingInit + arcLength) % 360
        elif directionOfTurn == "LEFT":
            centerAngle = bearingInit - 90
            newAngle = (centerAngle - arcLength + 180) % 360
            bearing_final = (bearingInit - arcLength) % 360
        else:
            raise ValueError(f"Unknown directionOfTurn: {directionOfTurn}")

        if centerPoint is None:
            centerPoint = RhumbLine.destinationPoint(
                LAT_init=LAT_init,
                LON_init=LON_init,
                distance=turnRadius,
                bearing=centerAngle,
            )

        finalPoint = RhumbLine.destinationPoint(
            LAT_init=centerPoint[0],
            LON_init=centerPoint[1],
            distance=turnRadius,
            bearing=newAngle,
        )
        return (finalPoint[0], finalPoint[1], bearing_final)

    @staticmethod
    def distance(rateOfTurn, TAS, timeOfTurn):
        """Arc distance [m] traveled during a constant-rate turn."""
        if TAS == 0:
            return 0
        bankAngle = Bada.bankAngle(rateOfTurn=rateOfTurn, v=TAS)
        arcLengthDegrees = rateOfTurn * timeOfTurn
        turnRadius = Bada.turnRadius_bankAngle(v=TAS, ba=bankAngle)
        return radians(arcLengthDegrees) * turnRadius
